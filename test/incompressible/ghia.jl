# Ghia, Ghia & Shin, J. Comput. Phys. 48 (1982), Re = 100, 129x129:
# u on the vertical centreline and v on the horizontal one.
const GHIA_U = [0.0547 -0.03717; 0.1016 -0.06434; 0.1719 -0.10150; 0.2813 -0.15662;
                0.4531 -0.21090; 0.5000 -0.20581; 0.6172 -0.13641; 0.7344  0.00332;
                0.8516  0.23151; 0.9531  0.68717; 0.9609  0.73722; 0.9688  0.78871; 0.9766 0.84123]
const GHIA_V = [0.0625  0.09233; 0.0703  0.10091; 0.0781  0.10890; 0.0938  0.12317;
                0.1563  0.16077; 0.2266  0.17507; 0.2344  0.17527; 0.5000  0.05454;
                0.8047 -0.24533; 0.8594 -0.22445; 0.9063 -0.16914; 0.9453 -0.10313; 0.9531 -0.08864]

"Largest difference with GHIA over the points held by this rank (x = y = 1/2 are element edges)."
function ghia_error(U, params)
    g = params.ins.g; X = params.mesh.coords; err = 0.0; np = 0
    for (tab, along, across, c) in ((GHIA_U, 2, 1, 1), (GHIA_V, 1, 2, 2)), row in eachrow(tab)
        for e = 1:g.nelem
            ids = [ip for ip in @view(g.conn[:, e]) if abs(X[across, ip] - 0.5) < 1e-9]
            length(ids) == g.ngl || continue
            ξ = X[along, ids]
            minimum(ξ) <= row[1] <= maximum(ξ) || continue
            val = sum(U[ids[i], c]*prod((row[1]-ξ[j])/(ξ[i]-ξ[j]) for j in eachindex(ξ) if j != i)
                      for i in eachindex(ξ))
            err = max(err, abs(val - row[2])); np += 1
            break
        end
    end
    return err, np
end
