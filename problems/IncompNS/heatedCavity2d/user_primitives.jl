# Variables whose gradients the viscous term diffuses (velocity, temperature), and output variables.
function user_primitives!(u, qe, uprimitive, ::TOTAL)
    uprimitive[1] = u[1]
    for c = 2:4
        uprimitive[c] = u[c]/u[1]
    end
end

function user_uout!(ip, ::TOTAL, uout, u, qe; p = 0.0, kwargs...)
    uout[1] = u[1]
    for c = 2:4
        uout[c] = u[c]/u[1]
    end
    uout[5] = p
end
