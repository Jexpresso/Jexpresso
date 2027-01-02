function solveAx(L, RHS, linear_solver...)
    
    prob = LinearProblem(L, RHS);    
    sol = solve(prob, linear_solver)
    
    return sol
end


#function solveAx_sparse(A, b)
#     return A\b
#end

"""
    add_reaction_term!(L, r, M)

L[i,i] += r*M[i] for every node (M: diagonal global mass vector).
Sparse L: the stiffness diagonal is structurally nonzero, so this only
changes stored values.
"""
function add_reaction_term!(L, r, M)
    iszero(r) && return L
    @inbounds for ip in eachindex(M)
        L[ip,ip] += r*M[ip]
    end
    return L
end

function standard_linsolve!(sem, params, qp, inputs, OUTPUT_DIR)

    RHS   = KernelAbstractions.zeros(inputs[:backend], TFloat, Int64(sem.mesh.npoin))
    Mdiag = KernelAbstractions.zeros(inputs[:backend], TFloat, Int64(sem.mesh.npoin))
    
    #-----------------------------------------------------
    # L*q = M*RHS   See algo 12.18 of Giraldo's book
    #-----------------------------------------------------
    for ip =1:sem.mesh.npoin
        RHS[ip] = user_source!(RHS[ip],
                               params.qp.qn[ip],
                               params.qp.qe[ip],
                               sem.mesh.npoin,
                               inputs[:CL], inputs[:SOL_VARS_TYPE];
                               neqs=1, x=sem.mesh.coords[1,ip], y=sem.mesh.coords[2,ip],
                               xmax=sem.mesh.xmax, xmin=sem.mesh.xmin,
                               ymax=sem.mesh.ymax, ymin=sem.mesh.ymin)
    end
    RHS = sem.matrix.M.*RHS

    #-----------------------------------------------------
    # L is the stiffness ∫∇ψ_I·∇ψ_J, so L*q = M*RHS is -∇²q = RHS.
    # Helmholtz/reaction term r*q: (L + r*M)*q = M*RHS, i.e.
    # -∇²q + r*q = RHS, with M the (diagonal) global mass.
    # Same for dense and sparse storage.
    #-----------------------------------------------------
    add_reaction_term!(sem.matrix.L, inputs[:rconst][1], sem.matrix.M)

    apply_boundary_conditions_lin_solve!(sem.matrix.L,
                                         0.0, params.qp.qe,
                                         params.mesh.coords,
                                         params.metrics.nx,
                                         params.metrics.ny,
                                         params.metrics.nz,
                                         sem.mesh.npoin,
                                         params.mesh.npoin_linear,
                                         params.mesh.poin_in_bdy_edge,
                                         params.mesh.poin_in_bdy_face,
                                         params.mesh.nedges_bdy,
                                         params.mesh.nfaces_bdy,
                                         params.mesh.ngl, params.mesh.ngr,
                                         params.mesh.nelem_semi_inf,
                                         params.basis.ψ, params.basis.dψ,
                                         0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                         RHS, 0.0, params.ubdy,
                                         params.mesh.connijk_lag,
                                         params.mesh.bdy_edge_in_elem,
                                         params.mesh.bdy_edge_type,
                                         params.ω, qp.neqs,
                                         params.inputs, params.AD, sem.mesh.SD;
                                         corner_far = sem.mesh.nsd == 2 ?
                                             [f[1] for f in laguerre_corner_far_nodes(sem.mesh.connijk_lag_corner, sem.mesh.coords,
                                                                                      sem.mesh.nelem_corner, sem.mesh.ngr)] : ())

    println(YELLOW_FG(string(" # Solve x=inv(A)*b: sparse storage ..............")))

    #solAxb = @btime solveAx($sem.matrix.L, $RHS, inputs[:ode_solver])
    #sol = solAxb.u
    solAxb = sem.matrix.L \ RHS
    sol = solAxb

    println(YELLOW_FG(string(" # Solve x=inv(A)*b: sparse storage .............. DONE")))
    args = (params.SD, sol, params.uaux, 1, 1,
            sem.mesh, nothing,
            nothing, nothing,
            0.0, 0.0, 0.0,
            OUTPUT_DIR, inputs,
            params.qp.qvars,
            params.qp.qoutvars,
            inputs[:outformat])

    write_output(args...; nvar=params.qp.neqs, qexact=params.qp.qe)

    return nothing
end
