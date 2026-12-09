@testset "Manual solver execution (upwind convergence)" begin
    params_50 = create_param_dict(:N => 50, :scheme => "upwind", :cfl => 0.5)
    params_100 = create_param_dict(:N => 100, :scheme => "upwind", :cfl => 0.5)
    sim_50 = advection_solver_1d(params_50)
    sim_100 = advection_solver_1d(params_100)
    calculate_all_stats!(sim_50, exact_advection)
    calculate_all_stats!(sim_100, exact_advection)

    t_len = length(sim_50.axes[get_time_dim(sim_50.domain)])
    @test haskey(sim_50.stats, :l1error)
    @test length(sim_50.stats[:mass]) == t_len
    initial_mass = sim_50.stats[:mass][1][1]
    @test all(m -> isapprox(m[1], initial_mass; rtol = 1e-12), sim_50.stats[:mass])

    err_50 = sim_50.stats[:l1error][end][1]
    err_100 = sim_100.stats[:l1error][end][1]
    @test err_100 < err_50
    @test 0.45 < (err_100 / err_50) < 0.55
    @test does_sim_data_exist(params_50)  # calculate_all_stats! saves by default
end

@testset "Statistics registry & custom statistics" begin
    params = create_param_dict(:N => 32, :scheme => "upwind", :cfl => 0.5, :test => "registry")
    sim = advection_solver_1d(params)
    nt = size(sim.u, 2)

    register_stat!(:total, :time)
    try
        # A statistic registered *after* the dataset was created is still evaluated
        calculate_all_stats!(sim, exact_advection; save = false)
        @test haskey(sim.stats, :total) && length(sim.stats[:total]) == nt
        @test get_kept_dims(:total, sim.domain) == [:t]

        # Re-registering with other kept dimensions makes the stored values stale
        register_stat!(:total, :all)
        calculate_all_stats!(sim, exact_advection; save = false)
        @test size(sim.stats[:total]) == size(sim.u)

        # A single dimension name is a valid kept dimension
        register_stat!(:total, :x)
        calculate_all_stats!(sim, exact_advection; save = false)
        @test size(sim.stats[:total]) == (size(sim.u, 1),)
        @test get_integration_measure(:total, sim.domain) ≈ sim.domain.spacing[2]

        # Kept dimensions are reported in domain order, whatever order the registry lists them in
        register_stat!(:total, [:t, :x])
        calculate_all_stats!(sim, exact_advection; save = false)
        @test get_kept_dims(:total, sim.domain) == [:x, :t]
        @test size(sim.stats[:total]) == size(sim.u)
        @test get_kept_indices(:total, sim.domain) == [1, 2]
    finally
        delete_stat!(:total)
    end
    @test !haskey(get_stat_registry(), :total)

    # add_stat! converts numbers, validates shapes and survives force_overwrite
    add_stat!(sim, :runtime, 1.5, Symbol[])
    add_stat!(sim, :series, collect(1.0:nt), :time)
    @test sim.stats[:runtime] == SVector(1.5) && sim.stats[:series][2] == SVector(2.0)
    @test_throws DimensionMismatch add_stat!(sim, :bad, collect(1.0:(nt + 1)), :time)
    calculate_all_stats!(sim, exact_advection; force_overwrite = true, save = false)
    @test sim.stats[:runtime] == SVector(1.5) && haskey(sim.stats, :series)

    # delete_stat! on a dataset removes value and registry entry
    delete_stat!(sim, :runtime)
    @test !haskey(sim.stats, :runtime) && !haskey(sim.domain.stat_registry, :runtime)

    # Reference-dependent statistics are dropped when no reference is given
    sim_noref = advection_solver_1d(create_param_dict(:N => 16, :test => "noref"))
    calculate_all_stats!(sim_noref; save = false)
    @test haskey(sim_noref.stats, :mass) && !haskey(sim_noref.stats, :l1error)

    # `calc_stat` may return plain numbers; they are stored as SVectors like everything else
    @test sim_noref.stats[:slice_count] == fill(SVector(Float64(size(sim_noref.u, 1))), size(sim_noref.u, 2))
    sim_L = particle_solver_1d(create_param_dict(:N => 4, :test => "slice_count"))
    calculate_all_stats!(sim_L; save = false)
    @test sim_L.stats[:slice_count] == fill(SVector(4.0), 3)
end

@testset "Lagrangian statistics & references" begin
    params_L = create_param_dict(:N => 10, :v => 2.0)
    sim_L = particle_solver_1d(params_L)
    @test sim_L isa LSimData{2, 1, 1, Float64}
    @test length(sim_L.x) == 3

    ref_L = generate_reference_simdata(exact_particle, params_L, sim_L.domain, (10, 3), Val(:lagrangian))
    @test ref_L isa LSimData && length(ref_L.u) == 3 && length(ref_L.u[1]) == 10
    ref_E = generate_reference_simdata(exact_particle, params_L, sim_L.domain, (20, 3), :eulerian)
    @test ref_E isa ESimData{2, 1, 1, Float64} && size(ref_E.u) == (20, 3) && all(==(SVector(1.0)), ref_E.u)

    add_stat!(sim_L, :execution_time, 0.042, Symbol[])
    @test haskey(sim_L.stats, :execution_time)
    @test get_kept_dims(:execution_time, sim_L.domain) == Symbol[]
    @test sim_L.stats[:execution_time] == SVector{1, Float64}(0.042)

    calculate_all_stats!(sim_L, exact_particle)
    # Time series
    @test haskey(sim_L.stats, :l1error)
    @test all(err -> isapprox(err[1], 0.0, atol = 1e-12), sim_L.stats[:l1error])
    # Per-particle field
    @test haskey(sim_L.stats, :pointwise_diff)
    @test length(sim_L.stats[:pointwise_diff]) == 3
    @test length(sim_L.stats[:pointwise_diff][1]) == 10
    @test all(diff -> isapprox(diff[1], 0.0, atol = 1e-12), sim_L.stats[:pointwise_diff][1])
    @test sim_L.stats[:execution_time] == SVector(0.042)

    # Static particles get per-particle fields too (one snapshot)
    static = create_sim_data([SVector(0.1 * i) for i in 1:5], ones(5), create_param_dict(:case => "static-L"))
    u_ana = PDEStudioCore.generate_pointwise_reference(static, st -> 1.0)
    field = PDEStudioCore._calc_stat!(static, u_ana, :pointwise_diff)
    @test length(field) == 1 && length(field[1]) == 5 && all(==(SVector(0.0)), field[1])

    # A step without particles has no maximum: NaN there, and the other statistics are still computed
    x = [[SVector(0.0), SVector(1.0)], SVector{1, Float64}[]]
    u = [[SVector(1.0), SVector(2.0)], SVector{1, Float64}[]]
    emptied = create_sim_data(x, u, [0.0, 1.0], create_param_dict(:case => "empty-step"))
    calculate_all_stats!(emptied; save = false)
    @test emptied.stats[:wave_height][1] == SVector(2.0) && isnan(emptied.stats[:wave_height][2][1])
    @test emptied.stats[:mass][2] == SVector(0.0)
end

@testset "Particle data: the particles of a time step share the domain's volume" begin
    lattice = vec([SVector(a, b) for a in range(-1.0, 1.0, length = 5), b in range(-1.0, 1.0, length = 5)])
    ones25 = fill(SVector(1.0), 25)
    # identical particles at t = 0, then they stay, spread out threefold, or lose particles
    stay = create_sim_data([lattice, lattice], [ones25, ones25], [0.0, 1.0], ParamDict())
    spread = create_sim_data([lattice, 3 .* lattice], [ones25, ones25], [0.0, 1.0], ParamDict())
    lost = create_sim_data([lattice, lattice[1:10]], [ones25, ones25[1:10]], [0.0, 1.0], ParamDict())
    for d in (stay, spread, lost)
        calculate_all_stats!(d; save = false)
    end
    # the measure is the box of the first time step over the particle count of the step, whatever happens later: a
    # field of ones has the volume of that box as its mass at every step
    @test stay.stats[:mass][1] == spread.stats[:mass][1] == lost.stats[:mass][1]
    @test stay.stats[:mass][1][1] ≈ 4.0      # 25 particles × 4/25
    @test spread.stats[:mass][2][1] ≈ 4.0    # (the box of a later step is no measure of the domain)
    @test lost.stats[:mass][2][1] ≈ 4.0      # 10 particles × 4/10
    # positions that aren't finite (particles that left) don't count
    nan = create_sim_data([lattice, [lattice; [SVector(NaN, NaN)]]], [ones25, [ones25; [SVector(0.0)]]], [0.0, 1.0],
                          ParamDict())
    calculate_all_stats!(nan; save = false)
    @test nan.stats[:mass][1][1] ≈ 4.0 && nan.stats[:mass][2][1] ≈ 4.0
    # bound overrides: their box at every step, with the step's particle count
    over = create_sim_data([lattice, 0.5 .* lattice[1:10]], [ones25, ones25[1:10]], [0.0, 1.0], ParamDict();
                           xmins = (-2, -2), xmaxs = (2, 2))
    calculate_all_stats!(over; save = false)
    @test over.stats[:mass][1][1] ≈ 16.0 && over.stats[:mass][2][1] ≈ 16.0
    # a first step without volume (one particle, more later): the box of all steps, as before
    late = create_sim_data([[SVector(0.0, 0.0)], lattice], [[SVector(1.0)], ones25], [0.0, 1.0], ParamDict())
    calculate_all_stats!(late; save = false)
    @test late.stats[:mass][1][1] ≈ 4.0 && late.stats[:mass][2][1] ≈ 4.0
    # static particles: their own box and count
    st = create_sim_data(lattice, ones25, ParamDict())
    calculate_all_stats!(st; save = false)
    @test st.stats[:mass][1] ≈ 4.0

    # The built-in example (a lattice in a rigid rotation, swept over the time step)
    ex = PDEStudioCore.Examples
    run(integrator, dt) = begin
        p = create_param_dict(:K => 10, :T => 2.0, :period => 1.0, :dt => dt, :integrator => integrator)
        d = ex.solve_particles_2d(p)
        calculate_all_stats!(d, ex.exact_particles_2d(p); save = false)
        d
    end
    euler = [run("euler", dt) for dt in (0.05, 0.02, 0.01)]
    # the same initial lattice has one mass at t = 0, whatever the time step does to it later
    @test first(euler[1].stats[:mass])[1] == first(euler[2].stats[:mass])[1] == first(euler[3].stats[:mass])[1]
    # explicit Euler scales every radius by g = (1 + (ω h)^2)^(steps / 2): the error at the end is (g - 1) Σ r0 times the
    # measure 4/100, and nothing else (a measure from the box at the end would multiply it by the drift once more)
    for d in euler
        r0 = [hypot(q...) for q in d.x[1]]
        g = maximum(hypot(q...) for q in d.x[end]) / maximum(r0)
        @test d.stats[:l1error][end][1] ≈ (g - 1) * sum(r0) * 4 / 100  rtol = 1e-10
    end
    orders = [log(euler[i].stats[:l1error][end][1] / euler[i + 1].stats[:l1error][end][1]) /
              log(euler[i].params[:dt] / euler[i + 1].params[:dt]) for i in 1:2]
    @test 1 < orders[2] < orders[1] < 2      # (approaching first order: the error is exp(ω² T h / 2) - 1)
    # a rigid rotation (RK4 keeps the radii): the mass doesn't change while the lattice turns (the box of each step
    # would double at 45°)
    m4 = first.(run("rk4", 0.05).stats[:mass])
    @test maximum(m4) ≈ minimum(m4)  rtol = 1e-6
end

@testset "Particle data: a measure that doesn't change over time gives the statistics of one measure" begin
    # Regression guard: data whose extent and particle count don't change (or bound overrides and a constant count)
    # gets the statistics of the dataset's measure (`domain.spacing`) at every step, as before the measure per step
    ref(xt) = SVector(sin(xt[1]) * cos(xt[2]), 1 + xt[3])
    base = vec([SVector(a, b) for a in range(0.0, 1.0, length = 4), b in range(0.0, 2.0, length = 6)])
    t = [0.0, 0.5, 1.0]
    vals(x, tn) = [ref(SVector(p..., tn)) .+ 0.01 * i for (i, p) in enumerate(x)]
    xs = [circshift(base, n) for n in 0:2]                               # the same positions, in another order
    fixed = create_sim_data(xs, [vals(xs[n], t[n]) for n in 1:3], t, ParamDict())
    xm = [base, 0.5 .* base, 0.25 .* base .+ Ref(SVector(0.1, 0.2))]   # moving, inside the overrides
    overridden = create_sim_data(xm, [vals(xm[n], t[n]) for n in 1:3], t, ParamDict(); xmins = (-1, -1), xmaxs = (2, 3))
    for d in (fixed, overridden)
        calculate_all_stats!(d, ref; save = false)
        ana = PDEStudioCore.generate_pointwise_reference(d, ref)
        for (name, kept) in d.domain.stat_registry
            kept === :time || continue
            a(n) = PDEStudioCore._stat_kind(name) === :data ? nothing : ana[n]
            expected = [PDEStudioCore._as_svector(PDEStudioCore._call_stat(Val(name), SVector(t[n]), d.u[n], a(n),
                                                                            d.domain), Val(2), Float64) for n in 1:3]
            @test haskey(d.stats, name) ? isequal(d.stats[name], expected) : is_all_nan(expected)
        end
        expected = PDEStudioCore._as_svector(calc_stat(Val(:spacetime_relative_mass), SVector{0, Float64}(),
                                                       reduce(vcat, d.u), reduce(vcat, ana), d.domain), Val(2), Float64)
        @test isequal(d.stats[:spacetime_relative_mass], expected)
    end

    # Particles made from a grid (a conversion) or a reference on a grid keep the grid's spacing
    params = create_param_dict(:N => 12, :scheme => "upwind", :cfl => 0.5, :measure_conv => true)
    native = advection_solver_1d(params)
    calculate_all_stats!(native; save = false)
    conv = convert_to_lagrangian(native)
    calculate_all_stats!(conv; force_overwrite = true, save = false)
    @test conv.stats[:mass] == vec(native.stats[:mass])
    ref_l = generate_reference_simdata(xt -> 1.0, params, native.domain, (11, 3), :lagrangian)
    calculate_all_stats!(ref_l; save = false)
    @test all(m -> m[1] ≈ 11 * (native.domain.maxs[1] - native.domain.mins[1]) / 10, ref_l.stats[:mass])
end

@testset "Derived datasets are never stored as the native run" begin
    params = create_param_dict(:N => 12, :scheme => "upwind", :cfl => 0.5, :sim_func_name => :advection_solver_1d,
                               :derived_test => true)
    @test !does_sim_data_exist(params)
    native = advection_solver_1d(params)
    exact = x -> SVector(sin(x[1] - x[2]) + 2.0)
    ref = generate_reference_simdata(exact, params, native.domain, (12, 5), :eulerian)
    @test ref.metadata[:derived] === :reference
    @test_logs (:warn, r"not saved") match_mode = :any calculate_all_stats!(ref, exact)
    @test !does_sim_data_exist(params)              # the next run would have loaded the exact solution as its result
    ref_l = generate_reference_simdata(exact, params, native.domain, (12, 5), :lagrangian)
    @test ref_l.metadata[:derived] === :reference
    conv = convert_to_lagrangian(native)
    @test conv.metadata[:derived] === :conversion && !haskey(native.metadata, :derived)
    @test_logs (:warn, r"not saved") match_mode = :any calculate_all_stats!(conv)
    @test !does_sim_data_exist(params)
    # saving deliberately makes it the data of these parameters
    save_sim_data(ref; verbose = false)
    @test does_sim_data_exist(params) && !haskey(ref.metadata, :derived)
    @test !haskey(load_sim_data(params).metadata, :derived)
    delete_sim_data(Dict(:derived_test => true))
end

@testset "Stale statistics of another representation are dropped" begin
    params = create_param_dict(:N => 12, :scheme => "upwind", :cfl => 0.5, :sim_func_name => :advection_solver_1d,
                               :stale_test => true)
    native = advection_solver_1d(params)
    register_stat!(:stale_profile, :x)       # a profile over x: not defined for particles
    @eval PDEStudioCore.calc_stat(::Val{:stale_profile}, fixed, u, ana, domain) = first(u)
    calculate_all_stats!(native, x -> 0.0; save = false)
    conv = convert_to_lagrangian(native)     # (carries the statistic and its record)
    @test haskey(conv.stats, :stale_profile) && stat_layer(conv, :stale_profile) === :reference
    calculate_all_stats!(conv, x -> 0.0; force_overwrite = true, save = false)
    @test !haskey(conv.stats, :stale_profile)
    delete_stat!(:stale_profile)
end
