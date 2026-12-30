# Momentum source ρ f, with f = cos(πx).
function user_source!(S, q, qe, npoin::Int64, ::CL, ::TOTAL; x = 0.0, kwargs...)
    S[1] = 0.0
    S[2] = q[1]*cos(π*x)
end
