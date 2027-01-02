#---------------------------------------------------------------------------------
# src/io/input_checks.jl — report the inputs of a run that nothing reads.
#
# A misspelled key in user_inputs.jl or in an overrides file used to be ignored in
# silence, the run going on with the default. run.jl now calls warn_unused_inputs
# once the overrides are merged. It only prints: nothing here changes a run.
#
# A key is known if it is described in input_schema.jl, listed below, or mentioned
# in one of the case's own files (initialize.jl, user_source.jl, ...), so a case
# can have inputs of its own without declaring them. test/test_input_schema.jl
# checks the list below against the code.
#
# Free of Jexpresso types, like input_schema.jl.
#---------------------------------------------------------------------------------

"""
Inputs the code reads that `INPUT_SCHEMA` does not describe. A new input goes either
there, with a description, or here.
"""
const OTHER_INPUT_KEYS = Set{Symbol}([
    :AD, :C1, :C2, :CL, :LST, :LST_files, :NNfile, :Nsamp, :Pr_lam, :Pr_t, :RT_S0_flux,
    :RT_T_space, :RT_amr_threshold, :RT_asm_ilu_tau, :RT_atmos_coupling, :RT_data_file,
    :RT_gmres_restart, :RT_gmres_tol, :RT_longwave, :RT_precond, :RT_radiative_heating,
    :RT_shortwave, :RT_δ_beam, :RT_μ0, :RT_ϕ0, :RT_ϵ_surface, :Sc_t, :adaptive_extra_meshes,
    :allow_geometric_filter, :amr_column_partition, :amr_start_time, :backend, :bulk_fluxes,
    :case, :cfl, :couple_time_tol, :crash_guard_inject_at, :cubed_sphere_map, :dosetimes,
    :dsgs_C1, :dsgs_C2, :dsgs_Cl, :dsgs_Cmin, :dsgs_Prt, :dsgs_conserved, :dsgs_conserved_prandtl,
    :dsgs_cutoff, :dsgs_freeze_stage, :dsgs_gamma, :dsgs_hold_steps, :dsgs_legacy_stencil,
    :dsgs_local_norms, :dsgs_local_rel, :dsgs_nazarov_energy, :dsgs_nodal_rho, :dsgs_norms,
    :dsgs_ref_weight, :dsgs_reference, :dsgs_rel, :dsgs_sensor, :dsgs_swe_g, :dsgs_swe_hmin,
    :entropy_variables, :exact_geometry, :extra_dimensions, :extra_dimensions_nelemx,
    :extra_dimensions_nelemy, :extra_dimensions_order, :extra_dimensions_xmax,
    :extra_dimensions_xmin, :extra_dimensions_ymax, :extra_dimensions_ymin, :filter_alpha,
    :filter_basis, :filter_dev_eqs, :filter_kcut, :filter_order, :filter_power, :filter_upper_deg,
    :filter_upper_eqs, :filter_upper_mu, :filter_upper_z0, :filter_upper_z1, :fluxaux_floor,
    :forcing_dn, :forcing_epsilon, :forcing_nf, :forcing_normalize, :forcing_seed, :forcing_tau,
    :galewsky_gravity, :gmsh_filename_c, :gstat_dz, :gstat_interval, :gstat_start,
    :hevi_linearization, :hevi_monitor, :hevi_update_freq, :hevi_vars, :hevi_verify,
    :hevi_wall_flux, :iconst, :ifirst_wall_node_index, :imex_algprec_nc, :imex_algprec_ncw,
    :imex_allow_amr, :imex_allow_schur_vdiff, :imex_allow_static_amr, :imex_atol,
    :imex_dirichlet_walls, :imex_filter_mode, :imex_implicit_qp, :imex_implicit_qt,
    :imex_keep_dt_amr, :imex_lateral_walls, :imex_linearization, :imex_mach, :imex_maxiter,
    :imex_monitor, :imex_monitor_every, :imex_precond, :imex_precond_build, :imex_restart,
    :imex_rtol, :imex_schur, :imex_schur_kernel, :imex_spectrum_maxdim, :imex_stability_guard,
    :imex_umax, :imex_update_freq, :imex_verify, :imex_wall_flux, :imex_warm_start,
    :implicit_vdiff, :ivisc_equations, :lEL_Sample, :lRT_amr_threshold, :lRT_from_data,
    :lRT_problem, :lRT_spatial_amr, :ladapt, :lagnesi, :laguerre_beta, :laguerre_tag,
    :lalloc_summary, :lambda_mount, :lcfl_dt, :lcfl_report, :lcfl_report_every, :lcheck_grid,
    :lcouple_cache_interp, :lcubed_sphere_angular_mesh, :ldsgs_global_norms, :ldsgs_nodal,
    :ldss_differentiation, :ldss_laplace, :lelementLearning, :les_filter_width, :les_projection,
    :lesprofile_vars, :lesspectra_vars, :lesstress_vars, :lfilter_upper, :lhevi, :limex,
    :linit_only, :llagrange_projection, :llaguerre_1d_left, :llaguerre_1d_right, :llaguerre_bc,
    :llump, :lmanufactured_solution, :lneumann, :loptimization, :loutput_pert, :lperiodic_laguerre,
    :lphysics_grid, :lplot_surf3d, :lpod, :lpositivity, :lprecompile_pass, :lprecompile_warmup,
    :lproject_to_sphere, :lrestart_amr, :lrestart_vtk, :lsaturation, :lschlieren, :lsparse,
    :lsphere_forcing, :lspherical_shell, :lstop_on_bad_grid, :lsutherland, :ltwo_stream_radiation,
    :luser_bc, :luser_function, :lvolume3d, :lwall_model, :lwarmup, :lxy_partition, :max_steps,
    :max_zelement_size_bottom, :max_zelement_size_top, :momentum_z_audit_interval,
    :momentum_z_filter, :momentum_z_tau2, :most_moisture_flux, :most_sfc_scheme,
    :ndiagnostics_outputs, :ndiagnostics_prints, :nely, :nelz, :nlay_pg, :nop_laguerre, :npx,
    :npy, :npz, :nsd, :numerical_flux, :nx_pg, :ny_pg, :penalty, :plot_axis, :plot_clims,
    :plot_colormap, :plot_dsgs, :plot_dsgs_floor, :plot_dsgs_log10, :plot_dsgs_vars,
    :plot_fieldlines, :plot_fieldlines_levels, :plot_hlines, :plot_log10, :plot_markers,
    :plot_overlap, :plot_overlay_on, :plot_profile_log10, :plot_profile_vars,
    :plot_profile_vlines, :plot_profile_x, :plot_profile_ylims, :plot_raster_nmax,
    :plot_time_unit, :plot_user, :plot_vars, :plot_vectors, :plot_vectors_n, :plot_vectors_ref,
    :plot_vlines, :plot_xlabel, :plot_ylabel, :pod_cmap, :pod_fields, :pod_figure_formats,
    :pod_max_memory_gb, :pod_method, :pod_nlat, :pod_nlon, :pod_nmodes, :pod_nmodes_plot,
    :pod_nsnapshots, :pod_nx, :pod_ny, :pod_subtract_mean, :pod_tend, :pod_time_label,
    :pod_time_scale, :pod_tstart, :pod_write_data, :pod_write_png, :pod_write_snapshots,
    :pod_write_vtk, :positive_water, :positivity_p_min, :positivity_report,
    :positivity_report_every, :positivity_rho_min, :qn_profile_dz, :qn_profile_interval,
    :quadrature_nodes, :rad_HG_g, :radiation_time_step, :radiative_relaxation, :rayleigh_friction,
    :rconst, :read_topo_latmax, :read_topo_latmin, :read_topo_lonmax, :read_topo_lonmin,
    :read_topo_zone, :restart_output_file_path, :restart_vtk_input_dir, :restart_vtk_iout,
    :schlieren_k, :sgs_n2_virtual, :sgs_sam_direction, :sgs_sam_direction_momentum,
    :sgs_sam_direction_scalar, :smoothing_factor, :sol_vars_names, :sp_Omega, :sphere_Omega,
    :sphere_gravity, :sphere_metrics, :sphere_radius, :statistics_online_interval,
    :statistics_online_start, :statistics_time, :storage_backend, :sutherland_S, :sutherland_Tref,
    :sutherland_muref, :topo_database, :topo_geoid, :uniform_zelement_size, :unweighted_tracers,
    :use_named_tuples, :user_heatflux, :uv_nudge_dz, :uv_nudge_interval, :uv_nudge_tau,
    :wall_zfloor_frac, :xfac_laguerre, :yfac_laguerre, :ymax, :ymin, :z0_m, :z_transition_end,
    :z_transition_start, :zmax, :zmin, :δhf, :δtotal_energy, :δvisc,
])

is_known_input(key::Symbol) = key in OTHER_INPUT_KEYS || input_spec(key) !== nothing

"Every `:name` written in the case's own files, `user_inputs.jl` aside."
function case_input_keys(case_dir)
    found = Set{Symbol}()
    visit(x::Expr)      = foreach(visit, x.args)
    visit(x::QuoteNode) = (x.value isa Symbol && push!(found, x.value); nothing)
    visit(x)            = nothing
    for name in readdir(case_dir)
        endswith(name, ".jl") && name != "user_inputs.jl" || continue
        visit(Meta.parseall(read(joinpath(case_dir, name), String); filename = name))
    end
    return found
end

"""
    unused_inputs(inputs, case_dir) -> Vector{Pair{Symbol,Union{Nothing,Symbol}}}

The keys of `inputs` that nothing reads, in alphabetical order, each with the known
key it most resembles, or `nothing`. Internal keys (leading underscore) are skipped.
"""
function unused_inputs(inputs::AbstractDict, case_dir)
    unknown = [k for k in keys(inputs) if k isa Symbol && !startswith(String(k), "_") && !is_known_input(k)]
    isempty(unknown) && return Pair{Symbol,Union{Nothing,Symbol}}[]
    of_case = case_input_keys(case_dir)
    # Not `filter!`: Jexpresso has a function of its own by that name.
    unused  = sort!([k for k in unknown if !(k in of_case)])
    candidates = sort!(union(Symbol[s.key for s in INPUT_SCHEMA], OTHER_INPUT_KEYS))
    return Pair{Symbol,Union{Nothing,Symbol}}[k => _closest_key(k, candidates) for k in unused]
end

"Print the inputs that nothing reads. Call it on one rank only."
function warn_unused_inputs(inputs::AbstractDict, case_dir; io::IO = stdout)
    unused = unused_inputs(inputs, case_dir)
    isempty(unused) && return nothing
    println(io, " # WARNING: these inputs have no effect, because nothing in Jexpresso or in this case reads them:")
    for (key, suggestion) in unused
        println(io, " #   :", key, suggestion === nothing ? "" : "   (did you mean :$suggestion?)")
    end
    return nothing
end

# Letters that are often typed in their Latin form: `dt` for `Δt`, `mu` for `μ`.
_plain_name(key::Symbol) = replace(lowercase(String(key)), "δ" => "d", "μ" => "mu")

"The candidate closest to `key`, if it is close enough to be a likely misspelling."
function _closest_key(key::Symbol, candidates)
    name  = _plain_name(key)
    limit = min(length(name) ÷ 3, 2)
    best, best_distance = nothing, limit + 1
    for candidate in candidates
        distance = _edit_distance(name, _plain_name(candidate))
        distance < best_distance && ((best, best_distance) = (candidate, distance))
    end
    return best
end

"Letters to insert, delete, replace, or swap with their neighbour, to turn `a` into `b`."
function _edit_distance(a::AbstractString, b::AbstractString)
    s, t = collect(a), collect(b)
    d = [i == 0 ? j : j == 0 ? i : 0 for i in 0:length(s), j in 0:length(t)]
    for i in eachindex(s), j in eachindex(t)
        d[i+1, j+1] = min(d[i, j+1] + 1, d[i+1, j] + 1, d[i, j] + (s[i] != t[j]))
        if i > 1 && j > 1 && s[i] == t[j-1] && s[i-1] == t[j]
            d[i+1, j+1] = min(d[i+1, j+1], d[i-1, j-1] + 1)
        end
    end
    return d[end, end]
end
