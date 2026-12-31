# Buoyancy; the part balanced by a hydrostatic pressure is left out.
function user_source!(S, q, qe, npoin::Int64, ::CL, ::TOTAL; kwargs...)
    fill!(S, 0.0)
    S[3] = q[4] - 0.5*q[1]
end
