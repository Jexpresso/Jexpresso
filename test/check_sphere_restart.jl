# julia --project=. test/check_sphere_restart.jl [--amr] continuous4 restart1 restart4 restart8
# julia --project=. test/check_sphere_restart.jl --jacc cpu1 gpu1 gpu2
# julia --project=. test/check_sphere_restart.jl --jacc-amr cpu1 gpu1 gpu2
# julia --project=. test/check_sphere_restart.jl --jacc-amr-l2 cpu1 gpu1 gpu2
# Add --swsphere before --jacc or --jacc-amr for the Galewsky runs.
using Test, Printf
using Jexpresso: _sphere_pieces, read_vtu_point_data, read_vtu_cell_data, _vtu_connectivity

const state_names = ["phi", "phiu", "phiv", "phiw"]
const jet = !isempty(ARGS) && first(ARGS) == "--swsphere"
jet && popfirst!(ARGS)
const history = ["dsgs_$(lag)_$v" for lag in ("qnm1", "qnm2") for v in state_names]
const fields = [state_names; "h"; "u"; "v"; "w"; jet ? ["vorticity"] : history]
const level2 = !isempty(ARGS) && first(ARGS) == "--jacc-amr-l2"
const adaptive = level2 || (!isempty(ARGS) && first(ARGS) in ("--amr", "--jacc-amr"))
forest(dir, i) = joinpath(dir, i == 0 ? "sphere_grid_ho.p4est" : @sprintf("sphere_%04d.p4est", i))

# Compare by global element and VTK corner, independent of the reader's node map.
function frame(dir, index, ranks, step; dt=100.0, viscosity=false)
    files = _sphere_pieces(dir, index)
    @test length(files) == ranks
    nop = jet ? 5 : 4
    base = jet ? 600 : 26968
    sub = nop^2
    nelem = sum(last(read_vtu_cell_data(file, String[])) for file in files) ÷ sub
    if adaptive
        @test isfile(forest(dir,index))
        @test nelem >= base
    else
        @test nelem == base
    end
    seen = falses(nelem)
    names = viscosity && !jet ? [fields; "mu_dsgs"] : fields
    out = Array{Float64}(undef, (nop+1)^2, nelem, 3 + length(names))
    for file in files
        keys = ["TimeValue", "restart_nparts", "restart_nop"]
        jet || append!(keys, ["dsgs_nhist","dsgs_dt"])
        meta, _ = read_vtu_point_data(file, keys; field_data=true)
        @test only(meta["TimeValue"]) == dt*step
        @test only(meta["restart_nparts"]) == ranks
        @test only(meta["restart_nop"]) == nop
        if !jet
            @test only(meta["dsgs_nhist"]) == step + 1
            @test only(meta["dsgs_dt"]) == dt
        end
        c, nc = read_vtu_cell_data(file, ["gel_id"])
        gids = Int.(c["gel_id"][1:sub:end])
        @test repeat(gids; inner=sub) == c["gel_id"]
        @test allunique(gids) && !any(seen[gids])
        seen[gids] .= true
        conn = reshape(_vtu_connectivity(file, 4nc), 4, sub, :) .+ 1
        # First corners, east edge, north edge, then the far corner.
        nodes = vcat(conn[1,:,:], conn[2,nop:nop:sub,:], conn[4,sub-nop+1:sub,:], conn[3,sub:sub,:])
        data, n = read_vtu_point_data(file, [names; "__coords__"])
        @test sort!(unique(vec(nodes))) == 1:n
        xyz = reshape(data["__coords__"], 3, :)
        for d in 1:3
            out[:,gids,d] = xyz[d,nodes]
        end
        for (v,k) in enumerate(names)
            out[:,gids,v+3] = data[k][nodes]
        end
    end
    @test all(seen) && all(isfinite,out)
    @test maximum(abs.(sqrt.(sum(abs2, view(out,:,:,1:3); dims=3)) .- 6.37122e6)) < 1e-6
    @test minimum(@view out[:,:,8]) > 0
    if jet
        @test out[:,:,8] ≈ out[:,:,4] ./ 9.80616
        @test maximum(abs, view(out,:,:,12)) > 0
        @test maximum(abs, view(out,:,:,11)) < 1e-9
    else
        @test out[:,:,8] == out[:,:,4] ./ 0.015
    end
    return out
end

function compare(dirs)
    length(dirs) == 4 || error("Expected continuous4 restart1 restart4 restart8 output directories")
    prev2 = frame(first(dirs), 2, 4, 2)[:,:,4:7]
    prev1 = frame(first(dirs), 3, 4, 3)[:,:,4:7]
    for step in 4:8
        ref = frame(first(dirs), step, 4, step)
        for (lag, values, columns) in ((1,prev1,12:15), (2,prev2,16:19))
            if !adaptive || read(forest(first(dirs),step)) == read(forest(first(dirs),step-lag))
                @test ref[:,:,columns] == values
            end
        end
        if adaptive
            @test size(ref,2) > 26968
            step in (5,7) && @test size(ref,2) != size(prev1,2)
        end
        @test maximum(abs, @view(ref[:,:,9:11])) > 0
        for (dir, ranks) in zip(dirs[2:end], (1,4,8))
            trial = frame(dir, step-4, ranks, step)
            if adaptive
                @test isequal(read(forest(first(dirs),step)), read(forest(dir,step-4)))
            end
            @test size(ref) == size(trial)
            err = [maximum(abs, view(trial,:,:,k) .- view(ref,:,:,k)) for k in axes(ref,3)]
            println("t=$(100step) ranks=$ranks max |Δh|=$(err[8]) max |Δvelocity|=$(maximum(err[9:11])) max |Δq|=$(maximum(err[4:7])) max |Δhistory|=$(maximum(err[12:19]))")
            @test maximum(err[1:3]) < 1e-6
            @test maximum(err[4:7]) < 1e-11
            @test err[8] < 1e-9
            @test maximum(err[9:11]) < 1e-11
            @test maximum(err[12:19]) < 1e-11
        end
        prev2, prev1 = prev1, ref[:,:,4:7]
    end
end

function compare_jacc(dirs)
    length(dirs) == 3 || error("Expected cpu1 gpu1 gpu2 output directories")
    dt = jet ? 30.0 : level2 ? 50.0 : adaptive ? 100.0 : 500.0
    stride, frames = adaptive ? (1, 8) : (parse(Int, get(ENV, "SPHERE_STEPS", "100")) ÷ 4, 4)
    sizes = Int[]
    for i in 0:frames
        ref = frame(dirs[1], i, 1, stride*i; dt, viscosity=i > 0)
        push!(sizes, size(ref,2))
        for (rank_count, dir) in enumerate(dirs[2:3])
            trial = frame(dir, i, rank_count, stride*i; dt, viscosity=i > 0)
            if adaptive
                @test read(forest(dirs[1],i)) == read(forest(dir,i))
                @test size(trial) == size(ref)
            end
            err = [maximum(abs, view(trial,:,:,k) .- view(ref,:,:,k)) for k in axes(ref,3)]
            if jet
                vel = maximum(err[9:11])
                println("frame=$i GPUs=$rank_count max |Δh|=$(err[8]) max |Δvelocity|=$vel max |Δvorticity|=$(err[12])")
                @test maximum(err[1:3]) < 1e-6
                @test maximum(err[4:7]) < 0.01
                @test err[8] < 1e-7
                @test vel < 1e-7
                @test err[12] < 1e-10
                continue
            end
            println("frame=$i GPUs=$rank_count max |Δh|=$(err[8]) max |Δvelocity|=$(maximum(err[9:11])) max |Δq|=$(maximum(err[4:7])) max |Δhistory|=$(maximum(err[12:19]))")
            @test maximum(err[1:3]) < 1e-6
            @test maximum(err[4:7]) < 1e-10
            @test err[8] < 1e-8
            @test maximum(err[9:11]) < 1e-10
            @test maximum(err[12:19]) < 1e-10
            if i > 0
                @test maximum(abs, @view trial[:,:,9:11]) > 0
                @test err[20] < 1e-8
                if stride*i > 2
                    @test maximum(@view trial[:,:,20]) > 0
                end
            end
        end
    end
    if jet && adaptive
        @test sizes == [fill(600, 3); fill(840, 6)]
    elseif adaptive
        @test sizes[1:3] == fill(level2 ? 107872 : 26968, 3)
        @test all(i -> sizes[i+1] > sizes[i], (3,5,7))
    end
end

if !isempty(ARGS) && first(ARGS) in ("--jacc", "--jacc-amr", "--jacc-amr-l2")
    @testset "Spherical shallow water JACC" begin
        compare_jacc(ARGS[2:end])
    end
else
    @testset "North Atlantic shell restart" begin
        compare(adaptive ? ARGS[2:end] : ARGS)
    end
end
