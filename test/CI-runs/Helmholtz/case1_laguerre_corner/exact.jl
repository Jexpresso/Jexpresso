# u = s(x) s(y), s(t) = sin(t/2) e^{-t/2}; -Δu + 10 u = S
_s(t)   = sin(t/2)*exp(-t/2)
_s2(t)  = -0.5*cos(t/2)*exp(-t/2)          # s''
u_exact(x, y) = _s(x)*_s(y)
S_exact(x, y) = -(_s2(x)*_s(y) + _s(x)*_s2(y)) + 10*_s(x)*_s(y)
