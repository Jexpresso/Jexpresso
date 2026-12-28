using SHA: sha256

# Snap sub-micrometre coordinate noise before sorting. Keep every repeated node.
node_keys(x) = round.(Int64, x .* 1e6)
node_order(k) = sortperm(eachcol(k); by=Tuple)
node_digest(k) = bytes2hex(sha256(reinterpret(UInt8, vec(htol.(k)))))

# Gridap (118fd2910) saved no coordinates. Rebuild the index from the terminal
# mesh in HDF5 node order, using mesh.coords[1:mesh.nsd, 1:mesh.npoin].
function write_gridap_order(io, coords)
    keys = node_keys(coords)
    order = node_order(keys)
    println(io, node_digest(keys))
    for row in Iterators.partition(order, 16)
        println(io, join(row, ' '))
    end
end

function match_nodes(coords, reference, layout)
    keys = node_keys(coords)
    order = node_order(keys)
    if isnothing(reference)
        digest, indices = open(layout) do io
            readline(io), parse.(Int, split(read(io, String)))
        end
        length(indices) == length(order) && isperm(indices) ||
            error("Invalid Gridap node permutation in $layout")
        perm = order[invperm(indices)]
        node_digest(keys[:, perm]) == digest ||
            error("AMR mesh differs from the Gridap mesh in $layout")
        return perm
    end
    refkeys = node_keys(reference)
    size(keys) == size(refkeys) || error("AMR node count or dimension differs")
    perm = order[invperm(node_order(refkeys))]
    keys[:, perm] == refkeys || error("AMR node coordinates differ")
    return perm
end

function comparison_order(c, ref, gen)
    layout = joinpath(@__DIR__, "$(c.eqs)_$(c.case).order")
    ref_time = joinpath(ref, "t.h5")
    isfile(ref_time) || return nothing
    reference = get(read_h5(ref_time), "node_coords", nothing)
    isnothing(reference) && !isfile(layout) && return nothing
    coords = get(read_h5(joinpath(gen, "t.h5")), "node_coords", nothing)
    isnothing(coords) && error("Missing AMR node coordinates. Rerun $(case_name(c)) in CI mode.")
    return match_nodes(coords, reference, layout)
end
