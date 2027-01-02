function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    
    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    if rank == 0
        println(" Initialize fields for 2D CompEuler with θ equation ........................ ")
    end
    
    #---------------------------------------------------------------------------------
    # Solution variables:
    #
    # NOTICE: while these names can be arbitrary, the length of this tuple
    # defines neqs, which is the second dimension of q = define_q()
    # 
    #---------------------------------------------------------------------------------
    qvars = ["ρ", "ρu", "ρv", "ρθ"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend]; neqs=length(qvars))
    #---------------------------------------------------------------------------------

    if (inputs[:backend] == CPU())
        PhysConst = PhysicalConst{Float64}()
    
        if (inputs[:case] === "rtb")
        
            xc = (mesh.xmax + mesh.xmin)/2
            yc = 2500.0 #m
            r0 = 2000.0 #m
        
            θref = 300.0 #K
            θc   =   2.0 #K
            for ip =1:mesh.npoin
            #for iel_g = 1:mesh.nelem
                #for j=1:mesh.ngl, i=1:mesh.ngl
                
                    #ip = mesh.connijk[iel_g,i,j]
                    x, y = mesh.coords[1,ip], mesh.coords[2,ip]
                    r = sqrt( (x - xc)^2 + (y - yc)^2 )
                    Δθ = 0.0 #K
                    if r < r0
                        Δθ = θc*(1.0 - r/r0)
                    end
                    θ = θref + Δθ
                    p    = PhysConst.pref*(1.0 - PhysConst.g*y/(PhysConst.cp*θ))^(PhysConst.cpoverR) #Pa
                    pref = PhysConst.pref*(1.0 - PhysConst.g*y/(PhysConst.cp*θref))^(PhysConst.cpoverR)
                    ρ    = perfectGasLaw_θPtoρ(PhysConst; θ=θ,    Press=p)    #kg/m³
                    ρref = perfectGasLaw_θPtoρ(PhysConst; θ=θref, Press=pref) #kg/m³

                    u = 0.0
                    v = 0.0

                    if inputs[:SOL_VARS_TYPE] == PERT()
                        q.qn[ip,1] = ρ - ρref
                        q.qn[ip,2] = ρ*u
                        q.qn[ip,3] = ρ*v
                        q.qn[ip,4] = ρ*θ - ρref*θref
                        q.qn[ip,end] = p
                    
                        #Store initial background state for plotting and analysis of pertuebations
                        q.qe[ip,1] = ρref
                        q.qe[ip,2] = u
                        q.qe[ip,3] = v
                        q.qe[ip,4] = ρref*θref
                        q.qe[ip,end] = pref
                    else
                        q.qn[ip,1] = ρ
                        q.qn[ip,2] = ρ*u
                        q.qn[ip,3] = ρ*v
                        q.qn[ip,4] = ρ*θ
                        q.qn[ip,end] = p

                        #Store initial background state for plotting and analysis of pertuebations
                        q.qe[ip,1] = ρref
                        q.qe[ip,2] = u
                        q.qe[ip,3] = v
                        q.qe[ip,4] = ρref*θref
                        q.qe[ip,end] = pref
                    end
                #end
            end
        
        else
            error(" ERROR: CompEuler: initialize.jl:\n assign value to inputs[:case]")
        end
    
        if inputs[:CL] == NCL()
            if inputs[:SOL_VARS_TYPE] == PERT()
                q.qn[:,2] .= q.qn[:,2]./(q.qn[:,1] + q.qe[:,1])
                q.qn[:,3] .= q.qn[:,3]./(q.qn[:,1] + q.qe[:,1])
                q.qn[:,4] .= q.qn[:,4]./(q.qn[:,1] + q.qe[:,1])
            
                #Store initial background state for plotting and analysis of pertuebations
                q.qe[:,4] .= q.qe[:,4]./q.qe[:,1]
            else
                q.qn[:,2] .= q.qn[:,2]./q.qn[:,1]
                q.qn[:,3] .= q.qn[:,3]./q.qn[:,1]
                q.qn[:,4] .= q.qn[:,4]./q.qn[:,1]

                #Store initial background state for plotting and analysis of pertuebations
                q.qe[:,4] .= q.qe[:,4]./q.qe[:,1]
            end
        end
        
    else
        if (inputs[:SOL_VARS_TYPE] == PERT())
            lpert = true
        else
            lpert = false
        end

        PhysConst = PhysicalConst{TFloat}()
        xc = TFloat((maximum(@view(mesh.coords[1,:])) + minimum(@view(mesh.coords[1,:])))/2)
        yc = TFloat(2500.0) #m
        rθ = TFloat(2000.0) #m

        θref = TFloat(300.0) #K
        θc   =   TFloat(2.0) #K
        k = initialize_gpu!(inputs[:backend])
        k(q.qn, q.qe, @view(mesh.coords[1,:]), @view(mesh.coords[2,:]), xc, rθ, yc, θref, θc, PhysConst, lpert; ndrange = (mesh.npoin))
    end

    if rank == 0
        println(" Initialize fields for 2D CompEuler with θ equation ........................ DONE ")
    end

    return q
end

@kernel function initialize_gpu!(qn, qe, x, y, xc, rθ, yc, θref, θc, PhysConst, lpert)
    ip = @index(Global, Linear)

    T = eltype(x)
    x = x[ip]
    y = y[ip]
    r = sqrt( (x - xc)^2 + (y - yc)^2 )
    Δθ = T(0.0) #K
    if r < rθ
        Δθ = T(θc*(T(1.0) - r/rθ))
    end
    θ = θref + Δθ
    p    = PhysConst.pref*(T(1.0) - PhysConst.g*y/(PhysConst.cp*θ))^(PhysConst.cpoverR) #Pa
    pref = PhysConst.pref*(T(1.0) - PhysConst.g*y/(PhysConst.cp*θref))^(PhysConst.cpoverR)
    ρ    = perfectGasLaw_θPtoρ(PhysConst; θ=θ,    Press=p)    #kg/m³
    ρref = perfectGasLaw_θPtoρ(PhysConst; θ=θref, Press=pref) #kg/m³

    u = T(0.0)
    v = T(0.0)

    qn[ip,1] = ρ - ρref
    qn[ip,2] = ρ*u
    qn[ip,3] = ρ*v
    qn[ip,4] = ρ*θ - ρref*θref
    qn[ip,end] = p

                    #Store initial background state for plotting and analysis of pertuebations
    qe[ip,1] = ρref
    qe[ip,2] = u
    qe[ip,3] = v
    qe[ip,4] = ρref*θref
    qe[ip,end] = pref

end

#------------------------------------------------------------------------------
# AMR with a Laguerre layer (CI case theta_laguerre_amr). Both hooks touch the
# Laguerre face (the top, y = ytop), so the layer is rebuilt on edges of
# different lengths, and the runtime step refines more of the face: new layer
# columns whose solution is interpolated from the old layer.
#------------------------------------------------------------------------------
function _touches_top(coords, connijk, iel, ngl, ytop)
    return any(coords[2, connijk[iel, i, j]] > ytop - 1.0 for i in 1:ngl, j in 1:ngl)
end
function _x_range(coords, connijk, iel, ngl)
    xs = [coords[1, connijk[iel, i, j]] for i in 1:ngl, j in 1:ngl]
    return minimum(xs), maximum(xs)
end
function _ytop(coords, connijk, nelem, ngl)
    y = maximum(coords[2, connijk[e, i, j]] for e in 1:nelem, i in 1:ngl, j in 1:ngl)
    return MPI.Allreduce(y, MPI.MAX, get_mpi_comm())
end

# Before t = 0: the elements on the top face with -1500 < x < 0.
function user_get_preadapt_flags!(adapt_flags, inputs, mesh, old_ad_lvl, connijk, nelem, ngl, max_level)
    ytop = _ytop(mesh.coords, connijk, nelem, ngl)
    for iel = 1:nelem
        adapt_flags[iel] = nothing_flag
        old_ad_lvl[iel] < max_level || continue
        x0, x1 = _x_range(mesh.coords, connijk, iel, ngl)
        if _touches_top(mesh.coords, connijk, iel, ngl, ytop) && x0 > -1500.0 - 1.0 && x1 < 1.0
            adapt_flags[iel] = refine_flag
        end
    end
end

# At run time: also the elements on the top face with 0 < x < 1500, and the
# bubble (θ' > 1 K). Nothing is coarsened below the levels set here.
function user_get_adapt_flags!(adapt_flags, inputs, old_ad_lvl, q, qe,
                               Tabs, qn, qc, qi, qr,
                               qs, qg, Pr, Ps, Pg,
                               S_micro, qsatt,
                               connijk, nelem, ngl,
                               coords,
                               max_level)
    ytop = _ytop(coords, connijk, nelem, ngl)
    for iel = 1:nelem
        adapt_flags[iel] = nothing_flag
        old_ad_lvl[iel] < max_level || continue
        ips = vec([connijk[iel, i, j] for i in 1:ngl, j in 1:ngl])
        dθ = (q[ips, 4] .+ qe[ips, 4]) ./ (q[ips, 1] .+ qe[ips, 1]) .- qe[ips, 4] ./ qe[ips, 1]
        x0, x1 = _x_range(coords, connijk, iel, ngl)
        top = _touches_top(coords, connijk, iel, ngl, ytop) && x0 > -1500.0 - 1.0 && x1 < 1500.0 + 1.0
        if top || any(dθ .> 1.0)
            adapt_flags[iel] = refine_flag
        end
    end
end
