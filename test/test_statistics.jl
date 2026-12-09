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

# --- Particle volumes as the integration measure ------------------------------------------------------------------

# A 1-D cloud of the centres of the cells with the widths `w` (scaled to [a, b]): positions and exact cell volumes
function vt_cells(w, a = 0.0, b = 1.0)
    e = a .+ (b - a) .* [0.0; cumsum(w) ./ sum(w)]
    return [SVector((e[i] + e[i + 1]) / 2) for i in eachindex(w)], diff(e)
end
# The same in 2-D: the tensor product of the cells of `wx` on [0, 1] and `wy` on [0, 2]
function vt_cells2(wx, wy)
    (xc, hx), (yc, hy) = vt_cells(wx), vt_cells(wy, 0.0, 2.0)
    return vec([SVector(x[1], y[1]) for x in xc, y in yc]), vec([a * b for a in hx, b in hy])
end
const VT_WIDTHS = [[1.0, 2.0, 0.5, 3.0, 1.5], [0.7, 1.0, 1.3, 2.0, 0.4, 0.9, 1.1, 2.2], [1.0, 4.0, 2.0]]   # 5, 8, 3 particles
vt_ref(xt) = SVector(1 + xt[1], xt[1]^2 - xt[2])
const VT_WARN = Base.CoreLogging.Warn

# Statistics that use the measure, or not (`VT_SEEN` records what they get)
const VT_SEEN = Tuple{Symbol, Any}[]
const VT_LOCK = ReentrantLock()
vt_seen!(name, m) = lock(() -> push!(VT_SEEN, (name, m)), VT_LOCK)
PDEStudioCore.calc_stat(::Val{:vt_plain}, fixed, u, domain) =                   # (without the keyword: as before)
    (vt_seen!(:vt_plain, nothing); sum(u) * get_integration_measure(:vt_plain, domain))
PDEStudioCore.calc_stat(::Val{:vt_kw}, fixed, u, domain; measure) = (vt_seen!(:vt_kw, measure); sum(u .* measure))
PDEStudioCore.calc_stat(::Val{:vt_refkw}, fixed, u, ana, domain; measure) =
    (vt_seen!(:vt_refkw, measure); sum(map((v, a) -> abs.(v - a), u, ana) .* measure))
PDEStudioCore.calc_stat(::Val{:vt_any}, fixed, u, domain; kwargs...) = (vt_seen!(:vt_any, values(kwargs)); 0.0)
PDEStudioCore.calc_stat(::Val{:vt_total}, fixed, u, domain; measure) = sum(u .* measure)   # (kept: none)
PDEStudioCore.calc_stat(::Val{:vt_point}, fixed, u, domain; measure) = (vt_seen!(:vt_point, measure); u[1])   # (kept: all)

@testset "Weighted sums and L2 norms: one weight per value" begin
    @test PDEStudioCore._wide_sum(identity, [SVector(1.0, 2.0), SVector(3.0, 4.0)], [0.5, 2.0]) == SVector(6.5, 9.0)
    @test PDEStudioCore._wide_sum((v, a) -> v - a, [SVector(1.0f0)], [SVector(3.0f0)], Float32[2]) === SVector(-4.0)
    @test PDEStudioCore._wide_sum(identity, SVector{1, Float32}[], Float32[]) === SVector(0.0)
    @test_throws DimensionMismatch PDEStudioCore._wide_sum(identity, [SVector(1.0)], [1.0, 2.0])
    # L2: the weights inside the sum, rescaled where the squares overflow or underflow
    l2v(u, m) = PDEStudioCore._wide_l2(v -> abs.(v), m, u)
    @test l2v([SVector(1e200, NaN), SVector(1e200, 1.0)], [0.5, 2.0]) ≈ SVector(sqrt(2.5) * 1e200, NaN) nans = true
    @test l2v([SVector(1e-200), SVector(3e-200)], [4.0, 1.0])[1] ≈ sqrt(13.0) * 1e-200
    @test l2v([SVector(1.0, 2.0), SVector(3.0, 4.0)], [1.0, 1.0]) ≈ l2v([SVector(1.0, 2.0), SVector(3.0, 4.0)], 1.0)
    @test l2v(SVector{1, Float64}[], Float64[]) == SVector(0.0)
    @test_throws ArgumentError l2v([SVector(1.0)], [-1.0])
end

@testset "Custom statistics get the integration measure through the keyword `measure`" begin
    xs, vs = first.(vt_cells.(VT_WIDTHS)), last.(vt_cells.(VT_WIDTHS))
    t = [0.0, 0.2, 1.0]
    u = [[SVector(1.0, p[1]) for p in x] for x in xs]
    names = (:vt_plain, :vt_kw, :vt_refkw, :vt_any, :vt_point)
    foreach(n -> register_stat!(n, n === :vt_point ? :all : :time), names)
    try
        seen(name) = [m for (n, m) in VT_SEEN if n === name]
        with = create_sim_data(xs, u, t, ParamDict())
        add_stat!(with, :volumes, vs, :all)
        without = create_sim_data(xs, u, t, ParamDict())
        grid = advection_solver_1d(create_param_dict(:N => 12, :scheme => "upwind", :cfl => 0.5, :vt_custom => true))
        # particle data with volumes: a vector per step (in at least Float64), in both layers; without the keyword: as
        # before; a method with `kwargs...` gets it too
        empty!(VT_SEEN)
        calculate_all_stats!(with, vt_ref; save = false)
        @test length(seen(:vt_kw)) == 3 && all(m -> m isa Vector{Float64}, seen(:vt_kw))
        @test sort(seen(:vt_kw); by = length) == sort(vs; by = length)
        @test all(m -> m isa Vector{Float64}, seen(:vt_refkw)) && length(seen(:vt_refkw)) == 3
        @test all(isnothing, seen(:vt_plain)) && length(seen(:vt_plain)) == 3
        @test all(m -> m isa NamedTuple{(:measure,)}, seen(:vt_any))
        @test with.stats[:vt_kw] ≈ with.stats[:mass]
        @test all(m -> m === 1.0, seen(:vt_point)) && length(seen(:vt_point)) == 16   # (one value per particle: no integration)
        # without volumes, and on grids: a number, the one `get_integration_measure` gives
        empty!(VT_SEEN)
        calculate_all_stats!(without, vt_ref; save = false)
        @test all(m -> m isa Float64, seen(:vt_kw)) && all(m -> m isa Float64, seen(:vt_refkw))
        @test without.stats[:vt_kw] ≈ without.stats[:vt_plain]   # (the same measure)
        empty!(VT_SEEN)
        calculate_all_stats!(grid, exact_advection; save = false)
        @test all(m -> m === grid.domain.spacing[1], seen(:vt_kw)) && all(m -> m isa Float64, seen(:vt_refkw))
        @test grid.stats[:vt_kw] ≈ grid.stats[:vt_plain]
        # the statistic without the keyword is unchanged by the volumes
        @test isequal(with.stats[:vt_plain], without.stats[:vt_plain])
        @test stat_layer(with, :vt_kw) === :simulation && stat_layer(with, :vt_refkw) === :reference
    finally
        foreach(delete_stat!, names)
    end
end

@testset "Particle volumes: the integration measure of particle data that has them" begin
    xs, vs = first.(vt_cells.(VT_WIDTHS)), last.(vt_cells.(VT_WIDTHS))
    t = [0.0, 0.2, 1.0]
    u = [[SVector(1.0, p[1]) for p in x] for x in xs]
    # (a) a non-uniform 1-D cloud whose particle count changes: a field of ones has the length of the domain at every
    # step, a linear field the integral of the midpoint rule (exact); with and without bound overrides (the volumes
    # count, not the box)
    for kw in ((;), (; xmins = (0,), xmaxs = (1,)))
        d = create_sim_data(xs, u, t, ParamDict(); kw...)
        add_stat!(d, :volumes, vs, :all)
        calculate_all_stats!(d, vt_ref; save = false)
        @test all(m -> m ≈ SVector(1.0, 0.5), d.stats[:mass])
        @test d.stats[:mass][3] == SVector(sum(vs[3]), sum(first.(xs[3]) .* vs[3]))   # (the weighted sum itself)
    end

    # (b) 2-D: ones integrate to the area 2, x y to 1/2 · 2 (midpoint rule on rectangles: exact for bilinear fields)
    (x1, v1), (x2, v2) = vt_cells2([1.0, 2.0, 1.5], [1.0, 3.0, 2.0, 1.0]), vt_cells2([2.0, 1.0], [1.0, 1.0, 0.5])
    u2 = [[SVector(1.0, p[1] * p[2]) for p in x] for x in (x1, x2)]
    d2 = create_sim_data([x1, x2], u2, [0.0, 1.0], ParamDict())
    add_stat!(d2, :volumes, [v1, v2], :all)
    calculate_all_stats!(d2; save = false)
    @test all(m -> m ≈ SVector(2.0, 1.0), d2.stats[:mass])

    # (c) a statistic that keeps no dimension is the sum over the steps times the time spacing (here (1 - 0) / 2)
    register_stat!(:vt_total, Symbol[])
    try
        d = create_sim_data(xs, u, t, ParamDict())
        add_stat!(d, :volumes, vs, :all)
        calculate_all_stats!(d, vt_ref; save = false)
        @test d.stats[:vt_total] ≈ sum(d.stats[:mass]) * 0.5
        @test d.stats[:vt_total] ≈ SVector(1.5, 0.75)
        # the preset's space-time mass ratio, by hand
        a = [vt_ref.(SVector.(first.(xs[n]), t[n])) for n in 1:3]
        num = sum(sum(u[n] .* vs[n]) for n in 1:3) * 0.5
        den = sum(sum(a[n] .* vs[n]) for n in 1:3) * 0.5
        @test d.stats[:spacetime_relative_mass] ≈ num ./ den
    finally
        delete_stat!(:vt_total)
    end

    # (d) norms and error statistics against weighted sums by hand
    w = [[SVector(sin(5p[1]) - 0.2n, 2 + p[1]) for p in xs[n]] for n in 1:3]
    function check_norms(d, w, vs, t; rtol)
        for n in eachindex(t)
            a = [vt_ref(SVector(p[1], t[n])) for p in d.x[n]]
            W, V, A = [Float64.(q) for q in w[n]], Float64.(vs[n]), [Float64.(q) for q in a]
            l1(f) = sum(map(f, W, A) .* V)
            l2(f) = sqrt.(sum(map((q, b) -> abs2.(f(q, b)), W, A) .* V))
            @test d.stats[:l1norm][n] ≈ l1((q, b) -> abs.(q)) rtol = rtol
            @test d.stats[:l2norm][n] ≈ l2((q, b) -> q) rtol = rtol
            @test d.stats[:l1error][n] ≈ l1((q, b) -> abs.(q - b)) rtol = rtol
            @test d.stats[:l2error][n] ≈ l2((q, b) -> q - b) rtol = rtol
            @test d.stats[:relative_l1error][n] ≈ l1((q, b) -> abs.(q - b)) ./ l1((q, b) -> abs.(b)) rtol = rtol
            @test d.stats[:relative_l2error][n] ≈ l2((q, b) -> q - b) ./ l2((q, b) -> b) rtol = rtol
            @test d.stats[:mass_signed_error][n] ≈ l1((q, b) -> q) - l1((q, b) -> b) rtol = rtol
            @test d.stats[:mass_error][n] ≈ abs.(l1((q, b) -> q) - l1((q, b) -> b)) rtol = rtol
            @test d.stats[:relative_mass][n] ≈ l1((q, b) -> q) ./ l1((q, b) -> b) rtol = rtol
        end
    end
    for T in (Float64, Float32)
        d = create_sim_data([SVector{1, T}.(x) for x in xs], [[SVector{2, T}(q) for q in s] for s in w], T.(t), ParamDict())
        add_stat!(d, :volumes, [T.(v) for v in vs], :all)
        calculate_all_stats!(d, vt_ref; save = false)
        @test eltype(d.stats[:l2norm]) == SVector{2, T}
        check_norms(d, [[SVector{2, T}(q) for q in s] for s in w], [T.(v) for v in vs], t; rtol = T === Float64 ? 1e-12 : 1e-5)
    end
    # extreme scales: the squares overflow or underflow, the L2 norms are rescaled (the weights stay inside the sum)
    for s in (1e170, 1e-170)
        ws = [[SVector(s * (1 + p[1]), s * n) for p in xs[n]] for n in 1:3]
        d = create_sim_data(xs, ws, t, ParamDict())
        add_stat!(d, :volumes, vs, :all)
        calculate_all_stats!(d; save = false)
        for n in 1:3, c in 1:2
            @test d.stats[:l2norm][n][c] ≈ Float64(sqrt(sum(big(q[c])^2 * big(v) for (q, v) in zip(ws[n], vs[n])))) rtol = 1e-12
        end
    end
    # Float16 data: the volumes and values in Float64 while summed
    h = create_sim_data([SVector{1, Float16}.(x) for x in xs], [[SVector{1, Float16}(300) for _ in x] for x in xs], Float16.(t),
                        ParamDict())
    add_stat!(h, :volumes, [Float16.(v) for v in vs], :all)
    calculate_all_stats!(h; save = false)
    @test all(n -> isapprox(h.stats[:l2norm][n][1], 300 * sqrt(sum(Float64.(Float16.(vs[n])))); rtol = 1e-3), 1:3)

    # (h) static particles: the volumes, no time spacing
    st = create_sim_data(xs[2], [SVector(2.0, p[1]) for p in xs[2]], ParamDict())
    add_stat!(st, :volumes, [vs[2]], :all)
    calculate_all_stats!(st, x -> SVector(2.0, 0.0); save = false)
    @test st.stats[:mass] ≈ SVector(2.0, 0.5) && st.stats[:l1error] ≈ SVector(0.0, 0.5)

    # static vectors of volumes: the first component counts; particles whose position isn't finite (that left) count 0
    d = create_sim_data(xs, u, t, ParamDict())
    add_stat!(d, :volumes, [[SVector(v, 99.0) for v in s] for s in vs], :all)
    calculate_all_stats!(d; save = false)
    @test all(m -> m ≈ SVector(1.0, 0.5), d.stats[:mass])
    xn = deepcopy(xs); xn[2] = [xn[2]; [SVector(NaN)]]
    d = create_sim_data(xn, [[SVector(1.0, isfinite(p[1]) ? p[1] : 7.0) for p in x] for x in xn], t, ParamDict())
    add_stat!(d, :volumes, [vs[1], [vs[2]; NaN], vs[3]], :all)
    @test_logs min_level = VT_WARN calculate_all_stats!(d; save = false)   # (usable: no warning)
    @test d.stats[:mass][2] ≈ SVector(1.0, 0.5)
end

@testset "Particle volumes: fallbacks to the uniform measure, with one warning" begin
    xs, vs = first.(vt_cells.(VT_WIDTHS)), last.(vt_cells.(VT_WIDTHS))
    t = [0.0, 0.2, 1.0]
    u = [[SVector(1.0, p[1]) for p in x] for x in xs]
    base = create_sim_data(xs, u, t, ParamDict())
    calculate_all_stats!(base, vt_ref; save = false)
    registered = sort!([k for k in keys(base.stats) if haskey(get_stat_registry(), k)])
    uniform(d) = all(k -> isequal(d.stats[k], base.stats[k]), registered) && Set(registered) ⊆ keys(d.stats)
    function bad(f)   # a copy of the data, its volumes set by `f`
        d = create_sim_data(xs, u, t, ParamDict())
        f(d)
        return d
    end
    set!(value, kept = :all) = d -> (d.stats[:volumes] = value; d.domain.stat_registry[:volumes] = kept)
    cases = [
        "keeps only time" => bad(d -> add_stat!(d, :volumes, sum.(vs), :time)),
        "no kept dimensions recorded" => bad(d -> d.stats[:volumes] = vs),
        "a step with another count" => bad(set!([vs[1], vs[2][1:7], vs[3]])),
        "a negative volume" => bad(set!([vs[1], [vs[2][1:7]; -0.1], vs[3]])),
        "a NaN volume" => bad(set!([vs[1], vs[2], [vs[3][1:2]; NaN]])),
        "an infinite volume" => bad(set!([[Inf; vs[1][2:end]], vs[2], vs[3]])),
    ]
    for (what, d) in cases
        @test_logs (:warn, r":volumes.*uniform") min_level = VT_WARN calculate_all_stats!(d, vt_ref; save = false)
        @test uniform(d)
    end
    # a pass with nothing to evaluate uses no measure: no warning (without a reference: with one, it evaluates the
    # reference layer again)
    @test_logs min_level = VT_WARN calculate_all_stats!(last(cases[end]); save = false)

    # a registered statistic :volumes is computed by the statistics pass, not the solver's data
    register_stat!(:volumes, :all)
    try
        @eval PDEStudioCore.calc_stat(::Val{:volumes}, fixed, u, domain) = 1.0
        d = create_sim_data(xs, u, t, ParamDict())
        calculate_all_stats!(d, vt_ref; save = false)   # (computes :volumes)
        @test_logs (:warn, r":volumes.*registered") min_level = VT_WARN calculate_all_stats!(d, vt_ref; force_overwrite = true, save = false)
        @test all(k -> isequal(d.stats[k], base.stats[k]), registered)
    finally
        delete_stat!(:volumes)
    end

    # grid data never uses a statistic :volumes
    params = create_param_dict(:N => 12, :scheme => "upwind", :cfl => 0.5, :vt_grid => true)
    g, gv = advection_solver_1d(params), advection_solver_1d(params)
    add_stat!(gv, :volumes, fill(0.5, size(gv.u)), :all)
    calculate_all_stats!(g, exact_advection; save = false)
    @test_logs min_level = VT_WARN calculate_all_stats!(gv, exact_advection; save = false)
    @test all(k -> isequal(g.stats[k], gv.stats[k]), keys(g.stats))
end
