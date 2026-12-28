#
# Helmholtz/case1 rotated by θ = 30°: s along the outward normal of the
# Laguerre face (s = 5), t along it, u = sin(s/2) exp(-s/2) cos(t) and
# -∇²u + 10 u = S (10 = :rconst). Exact everywhere, also in the layer.
#
oblique_θ() = deg2rad(30.0)
_oblique_st(x, y) = (cos(oblique_θ())*x + sin(oblique_θ())*y, -sin(oblique_θ())*x + cos(oblique_θ())*y)
function oblique_exact(x, y)
    s, t = _oblique_st(x, y)
    return sin(s/2)*exp(-s/2)*cos(t)
end
function oblique_source(x, y)
    s, t = _oblique_st(x, y)
    f = (cos(s/2)*exp(-s/2)*cos(t))/2 + sin(s/2)*exp(-s/2)*cos(t)   # -∇²u
    return f + 10*oblique_exact(x, y)
end
