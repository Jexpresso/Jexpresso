#=============================================================================
 incompressible/boundary.jl -- what the pressure solve needs to know about the
 boundary conditions. They are the case's usual user_bc_dirichlet!, detected and
 imposed on the state by bc_constraints.jl.

   momentum set (all or its normal part)  -> velocity boundary
   no momentum set                        -> outlet: the pressure is given there,
                                             :incomp_outlet_pressure (tag => value), 0 by default
=============================================================================#

struct InsBC
    node::Vector{Int}           # nodes with constrained velocity
    P::Matrix{Float64}          # (nd*nd, nnode) projector on their free directions
    fixed::BitMatrix            # (npoin, neqs-1): prescribed values, momentum first
    pnode::Vector{Int}          # outlet nodes and their pressure
    pval::Vector{Float64}
    has_p::Bool                 # any outlet, over all ranks
    cnt::Matrix{Float64}        # (npoin, nd) scratch
end

function build_ins_bc(bc, g::InsGeometry, params, inputs)
    nd = g.nd
    fixed = falses(g.npoin, params.neqs-1)
    normals = Dict{Int,Matrix{Float64}}()
    psum = zeros(g.npoin, 2)                    # sum of outlet pressures, number of outlets
    if bc !== nothing
        fixed .= @view bc.fixmask[:, 2:params.neqs]
        for (k, ip) in enumerate(bc.np_ip)
            normals[ip] = I - reshape(bc.np_P[:, k], nd, nd)
        end
        pout = get(inputs, :incomp_outlet_pressure, Dict{String,Float64}())
        _ins_each_bc(bc, params, params.qp.qn, Float64(params.tspan[1])) do e, ip, qbdy
            if !any(k -> _bc_isset(qbdy[k]), 2:nd+1)
                psum[ip, 1] += get(pout, bc.b_tag[e], 0.0)
                psum[ip, 2] += 1
            end
        end
    end
    ins_dss!(psum, g)
    node = Int[]; P = Vector{Float64}[]
    for ip = 1:g.npoin
        any(@view fixed[ip, 1:nd]) || haskey(normals, ip) || continue
        S = get(normals, ip, zeros(nd, nd)) + Diagonal([fixed[ip, c] ? 1.0 : 0.0 for c = 1:nd])
        E = eigen(Symmetric(S))
        Q = Matrix{Float64}(I, nd, nd)
        for k = 1:nd
            E.values[k] > 1e-8 && (v = E.vectors[:, k]; Q .-= v * v')
        end
        Q[abs.(Q) .< 1e-14] .= 0.0
        push!(node, ip); push!(P, vec(Q))
    end
    pnode = findall(>(0), @view psum[:, 2])
    has_p = ins_max(g.inner, isempty(pnode) ? 0.0 : 1.0) > 0
    return InsBC(node, isempty(P) ? zeros(nd*nd, 0) : reduce(hcat, P), fixed,
                 pnode, psum[pnode, 1] ./ psum[pnode, 2], has_p, zeros(g.npoin, nd))
end

# f(entry, node, qbdy) for every boundary entry, with the case's values at (q, t)
function _ins_each_bc(f, bc, params, q, t)
    m = params.mesh
    qbdy = zeros(size(params.qp.qe, 2))
    SOL = params.SOL_VARS_TYPE
    for e = 1:length(bc.b_ip)
        ip = bc.b_ip[e]
        fill!(qbdy, _BC_SENTINEL)
        _bc_user!(bc.SD, @view(q[ip, :]), @view(m.coords[:, ip]), t, bc.b_tag[e], qbdy,
                  bc.b_n[1, e], bc.b_n[2, e], bc.b_n[3, e],
                  m.xmin, m.xmax, m.ymin, m.ymax, m.zmin, m.zmax, @view(params.qp.qe[ip, :]), SOL)
        f(e, ip, qbdy)
    end
    return nothing
end

"""
    ins_bc_velocity!(V, b, bc, q, ρ, t, params, g)

Prescribed velocity at time `t` in the fixed components of `V`, zero elsewhere. A node on
several boundary entities takes the average of the values they give.
"""
ins_bc_velocity!(V, b::InsBC, bc, q, ρ, t, params, g::InsGeometry) = ins_bc_values!(V, b, bc, q, ρ, t, params, g, 2:g.nd+1)

"The same for the equations `eqs`, one column of `V` each: their prescribed value divided by ρ."
function ins_bc_values!(V, b::InsBC, bc, q, ρ, t, params, g::InsGeometry, eqs)
    cnt = @view b.cnt[:, 1:length(eqs)]
    fill!(V, 0.0); fill!(cnt, 0.0)
    bc === nothing && return V
    _ins_each_bc(bc, params, q, t) do e, ip, qbdy
        for (c, ieq) in enumerate(eqs)
            if b.fixed[ip, ieq-1] && _bc_isset(qbdy[ieq])
                V[ip, c] += qbdy[ieq]/ρ[ip]
                cnt[ip, c] += 1
            end
        end
    end
    ins_dss!(V, g); ins_dss!(cnt, g)
    @inbounds for (c, ieq) in enumerate(eqs), ip = 1:g.npoin
        b.fixed[ip, ieq-1] || continue
        cnt[ip, c] > 0 || error("Incompressible solver: user_bc_dirichlet! prescribed a variable at the ",
                                "start of the run but gives it no value at t = $t. Which variables a boundary ",
                                "prescribes must not change in time.")
        V[ip, c] /= cnt[ip, c]
    end
    return V
end

"Remove the constrained directions of `X`."
function ins_project_bc!(X, b::InsBC)
    nd = size(X, 2)
    P  = b.P
    @inbounds for (k, ip) in enumerate(b.node)
        x = ntuple(c -> c <= nd ? X[ip, c] : 0.0, 3)
        for c = 1:nd
            t = 0.0
            for d = 1:nd
                t += P[c + (d-1)*nd, k] * x[d]
            end
            X[ip, c] = t
        end
    end
    return X
end
