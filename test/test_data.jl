PARAMS_CONV = create_param_dict(:N => 40, :scheme => "upwind", :cfl => 0.5, :test_mode => "conversion")

@testset "Conversions & caching" begin
    sim_base = advection_solver_1d(PARAMS_CONV)
    add_stat!(sim_base, :u_copy, deepcopy(sim_base.u), :all)
    add_stat!(sim_base, :profile, sim_base.u[:, end], :x)
    save_sim_data(sim_base; overwrite = true)
    @test does_sim_data_exist(PARAMS_CONV)
    nt = size(sim_base.u, 2)

    @testset "On-the-fly conversion (cache disabled)" begin
        enable_cache!(false)
        sim_L = load_sim_data(PARAMS_CONV, Val(:lagrangian))
        @test sim_L isa LSimData{2, 1, 1, Float64}
        @test !does_sim_data_exist(PARAMS_CONV, Val(:lagrangian))
        @test sim_L.stats[:Solution] === sim_L.u
        @test sim_L.stats[:u_copy] == sim_L.u        # full fields become particle fields
        @test length(sim_L.stats[:profile]) == nt    # spatial fields are repeated per step
        @test sim_L.x[1] === sim_L.x[end]            # stationary particles share their positions

        sim_E = load_sim_data(PARAMS_CONV, :eulerian, (20, 30))
        @test sim_E isa ESimData && size(sim_E.u) == (20, 30)
        @test size(sim_E.stats[:u_copy]) == (20, 30) && size(sim_E.stats[:profile]) == (20,)
        @test !does_sim_data_exist(PARAMS_CONV, Val(:eulerian), (20, 30))
        @test does_sim_data_exist(PARAMS_CONV, Val(:eulerian), size(sim_base.u))  # native resolution
    end

    @testset "Persistent conversion (cache enabled)" begin
        enable_cache!(true)
        try
            load_sim_data(PARAMS_CONV, Val(:lagrangian))
            @test does_sim_data_exist(PARAMS_CONV, Val(:lagrangian))
            @test "conv_L" in list_available_conversions(PARAMS_CONV)
            load_sim_data(PARAMS_CONV, Val(:eulerian), (25, 30))
            @test does_sim_data_exist(PARAMS_CONV, Val(:eulerian), (25, 30))
            @test "conv_E_25x30" in list_available_conversions(PARAMS_CONV)
            # Rewriting the raw data drops the now stale caches
            save_sim_data(sim_base; overwrite = true)
            @test isempty(list_available_conversions(PARAMS_CONV))
        finally
            enable_cache!(false)
        end
    end

    @testset "Scatter (Lagrangian -> Eulerian)" begin
        sim_L = load_sim_data(PARAMS_CONV, Val(:lagrangian))
        sim_E = convert_to_eulerian(sim_L, (30, nt))
        @test size(sim_E.u) == (30, nt) && sim_E.axes[2] == sim_L.t
        @test size(sim_E.stats[:u_copy]) == (30, nt)
        @test !any(v -> any(isnan, v), sim_E.u)  # every cell is reached
        # Scattering grid nodes back onto the same grid reproduces the data
        sim_same = convert_to_eulerian(sim_L, size(sim_base.u))
        @test all(isapprox.(first.(sim_same.u), first.(sim_base.u); atol = 1e-8))
        # Fewer time slices pick the nearest recorded snapshots
        sim_few = convert_to_eulerian(sim_L, (30, 5))
        @test size(sim_few.u) == (30, 5)
        @test sim_few.axes[2][1] == sim_L.t[1] && sim_few.axes[2][end] ≈ sim_L.t[end]
        @test_throws ArgumentError convert_to_eulerian(sim_L, (30,))
    end

    @testset "Derived datasets never replace the native data" begin
        sim_L = load_sim_data(PARAMS_CONV, Val(:lagrangian))
        @test_logs (:warn, r"not saved") match_mode = :any calculate_all_stats!(sim_L, nothing)
        @test load_sim_data(PARAMS_CONV) isa ESimData

        ref = generate_reference_simdata(exact_advection, PARAMS_CONV, sim_base.domain, (10, 5), :eulerian)
        @test_logs (:warn, r"not saved") match_mode = :any calculate_all_stats!(ref, exact_advection)
        @test size(load_sim_data(PARAMS_CONV).u) == size(sim_base.u)
        @test haskey(ref.stats, :mass)  # the statistics are still computed in memory

        # ... also at the native resolution, where representation, shape and parameters all match
        ref_native = generate_reference_simdata(exact_advection, PARAMS_CONV, sim_base.domain, size(sim_base.u), :eulerian)
        @test_logs (:warn, r"not saved") match_mode = :any calculate_all_stats!(ref_native, exact_advection)
        @test load_sim_data(PARAMS_CONV).u == sim_base.u
        # while the native dataset itself (with other statistics) is saved
        native = load_sim_data(PARAMS_CONV)
        calculate_all_stats!(native, exact_advection)
        @test haskey(load_sim_data(PARAMS_CONV).stats, :l1error)
    end

    @testset "Bookkeeping entries are written atomically" begin
        p = create_param_dict(:N => 20, :scheme => "upwind", :cfl => 0.5, :test_mode => "atomic")
        sim = advection_solver_1d(p)
        calculate_all_stats!(sim, exact_advection)
        file = get_file_name(p)
        PDEStudioCore._set_key!(file, "bookkeeping_flag", true)
        flag() = load_sim_data(calculate_hash(get_clean_params(p))[1:12]; key = "bookkeeping_flag")
        @test flag() == true
        # Nothing to compute, only the flag changes: the file is replaced (new inode), not modified in place
        inode, size0 = stat(file).inode, filesize(file)
        calculate_all_stats!(sim)   # (nothing to compute without a reference: the file isn't touched)
        @test flag() == true && stat(file).inode == inode
        PDEStudioCore._set_key!(file, "bookkeeping_flag", false)   # (a changed entry: the file is replaced)
        @test flag() == false && stat(file).inode != inode
        @test load_sim_data(p).u == sim.u && haskey(load_sim_data(p).stats, :l1error)
        # Flag updates don't rewrite the data (the file grows by little), and leave no temporary files behind
        for v in (true, false, true, false)
            PDEStudioCore._set_key!(file, "bookkeeping_flag", v)
        end
        @test filesize(file) <= size0 + 4096 && load_sim_data(p).u == sim.u
        @test !any(f -> endswith(f, ".tmp"), readdir(dirname(file)))
        # Entries of types this session doesn't know survive a bookkeeping update unchanged (another process
        # writes and reads them back)
        jl = Base.julia_cmd()
        proj = Base.active_project()
        foo_file = joinpath(mktempdir(), "foreign.jld2")
        def = "using PDEStudioCore; using PDEStudioCore.JLD2; struct ForeignEntry; a::Int; end"
        run(`$jl --project=$proj -e "$def; jldsave($(repr(foo_file)); foo = ForeignEntry(7))"`)
        PDEStudioCore._set_key!(foo_file, "bookkeeping_flag", true)
        @test success(`$jl --project=$proj -e "$def; x = load($(repr(foo_file)), \"foo\"); exit(x isa ForeignEntry && x.a == 7 ? 0 : 1)"`)
        # Here the type is unknown, so rewriting the data warns about the entry; also when the unknown type is
        # only an element type (a type defined in an anonymous module can't be found again by JLD2)
        @test PDEStudioCore._is_reconstructed(PDEStudioCore.JLD2.load(foo_file, "foo"))
        anon = Module()
        Core.eval(anon, :(struct Hidden; a::Int; end))
        hidden_file = joinpath(mktempdir(), "hidden.jld2")
        PDEStudioCore.JLD2.jldsave(hidden_file; v = [Base.invokelatest(anon.Hidden, 1)])
        @test PDEStudioCore._is_reconstructed(PDEStudioCore.JLD2.load(hidden_file, "v"))
        @test !PDEStudioCore._is_reconstructed([1.0, 2.0]) && !PDEStudioCore._is_reconstructed(Dict(:a => 1))
        # ... also a type stored as a value (JLD2.UnknownType) and values inside untyped containers, named in the warning
        PDEStudioCore.JLD2.jldsave(hidden_file; t = anon.Hidden, anyv = Any[1, Base.invokelatest(anon.Hidden, 2)],
                                   d = Dict{Symbol, Any}(:h => anon.Hidden), nested = Any[Any[(1, anon.Hidden)]])
        for k in ("t", "anyv", "d", "nested")
            found = PDEStudioCore._reconstructed_type(PDEStudioCore.JLD2.load(hidden_file, k))
            @test found !== nothing && occursin("Hidden", found)
        end
        @test !PDEStudioCore._is_reconstructed(Any[1, "a", (2, :b), Float64]) &&
              !PDEStudioCore._is_reconstructed(Dict{Symbol, Any}(:a => [1.0], :T => Float32))
        # ... also untyped containers inside typed ones, NamedTuples, pairs, and the values of a large dictionary
        H = Base.invokelatest(anon.Hidden, 3)
        big = Dict{Symbol, Any}(Symbol("k", i) => i for i in 1:10^4)
        big[:z] = H
        PDEStudioCore.JLD2.jldsave(hidden_file; vv = [Any[H]], dd = Dict("run" => Dict{Symbol, Any}(:h => anon.Hidden)),
                                   nt = (a = 1, b = Any[H]), pr = :p => Any[H], big = big, st = Set{Any}([H]),
                                   sd = Dict{Symbol, Any}(:s => Set{Any}([H])))
        for k in ("vv", "dd", "nt", "pr", "big", "st", "sd")
            @test PDEStudioCore._is_reconstructed(PDEStudioCore.JLD2.load(hidden_file, k))
        end
        # the cost is bounded per entry (nested untyped data with 8·10^5 leaves took seconds and GiBs on every rewrite)
        nested = Any[Any[Any[Any[0.0 for _ in 1:30] for _ in 1:30] for _ in 1:30] for _ in 1:30]
        PDEStudioCore._reconstructed_type(nested)
        @test @elapsed(PDEStudioCore._reconstructed_type(nested)) < 2   # (milliseconds; it took seconds)
        # ... also for many containers of a wide element type: whether a type can hide other types is checked once per
        # type (it was checked again for every container), so the check records one entry per distinct type
        wide = Any[Dict{Symbol, NTuple{8, NTuple{8, Float64}}}() for _ in 1:10^4]
        state = (budget = Ref(PDEStudioCore._RECONSTRUCTED_VISITS), seen = Dict{Any, Union{Nothing, String}}(),
                 hides = Dict{Any, Bool}())
        @test isnothing(PDEStudioCore._reconstructed_type(wide, 4, state)) && length(state.hides) == 3
        # the pattern is anchored: a type `Reconstructed` of a module whose name ends in JLD2 is no reconstruction
        M = Module(:MyJLD2)
        Core.eval(M, :(struct Reconstructed end))
        @test !PDEStudioCore._is_reconstructed(Base.invokelatest(M.Reconstructed))
        # the warning on a rewrite names the missing type
        dest = joinpath(mktempdir(), "dest.jld2")
        PDEStudioCore.JLD2.jldopen(dest, "w") do d
            PDEStudioCore.JLD2.jldopen(hidden_file, "r") do src
                @test_logs (:warn, r"contains a type that isn't loaded.*Hidden") match_mode = :any PDEStudioCore._copy_entry!(d, src, "vv")
            end
        end
        # The store keeps no links: a writer refuses one, the link and its target stay as they are
        link = foo_file * ".link.jld2"
        symlink(foo_file, link)
        @test_throws r"symbolic link" PDEStudioCore._set_key!(link, "bookkeeping_flag", false)
        @test islink(link) && PDEStudioCore.JLD2.load(foo_file, "bookkeeping_flag") == true

        # Unchanged entries don't touch the file at all
        inode = stat(file).inode
        calculate_all_stats!(sim)
        @test stat(file).inode == inode
    end

    @testset "Resampling keeps non-uniform axes it does not resample" begin
        x = collect(range(0.0, 1.0, length = 11))
        t = [0.0, 0.1, 0.3, 0.7, 1.5]                      # adaptive time steps
        s = create_sim_data(x, [SVector(xi + ti) for xi in x, ti in t], t, create_param_dict(:case => "nonuniform"))
        add_stat!(s, :series, collect(1.0:5.0), :time)
        r = resample_eulerian(s, (21, 5))
        @test r.axes[2] == t && r.stats[:series] == s.stats[:series]
        @test r.u[end, 3] ≈ s.u[end, 3]
        r2 = resample_eulerian(s, (11, 3))                 # time is resampled: uniform, nearest snapshot
        @test r2.axes[2] ≈ [0.0, 0.75, 1.5] && length(r2.stats[:series]) == 3
    end

    @testset "Static data" begin
        x = collect(range(0.0, 1.0, length = 6))
        y = collect(range(0.0, 2.0, length = 5))
        s = create_sim_data((x, y), [SVector(xi + yi) for xi in x, yi in y], create_param_dict(:case => "static-conv"))
        L = convert_to_lagrangian(s)
        @test L isa LSimData{2, 2, 1, Float64} && length(L.t) == 1 && length(L.x[1]) == 30
        E = convert_to_eulerian(L, (6, 5))
        @test all(isapprox.(first.(E.u), first.(s.u); atol = 1e-8))
        R = resample_eulerian(s, (11, 9))
        @test size(R.u) == (11, 9) && R.u[1, 1] ≈ s.u[1, 1] && R.u[end, end] ≈ s.u[end, end]
        @test resample_eulerian(s, (6, 5)) === s
    end

    @testset "Resampling doesn't spread a NaN node to nodes it doesn't touch" begin
        x = collect(0.0:4.0)
        v = [1.0, NaN, 3.0, 4.0, 5.0]
        s = create_sim_data(x, [SVector(a + ti) for a in v, ti in (0.0, 1.0)], [0.0, 1.0], create_param_dict(:case => "nan-resample"))
        add_stat!(s, :profile, [SVector(a) for a in v], :x)
        r = resample_eulerian(s, (9, 2))
        # new nodes on old nodes keep their values; only the nodes inside a cell with the NaN node are NaN
        expected = [1.0, NaN, NaN, NaN, 3.0, 3.5, 4.0, 4.5, 5.0]
        @test isequal(first.(r.u[:, 1]), expected) && isequal(first.(r.stats[:profile]), expected)
        # an axis whose resolution doesn't change is an exact copy along it
        r2 = resample_eulerian(s, (5, 3))
        @test isequal(r2.u[:, 1], s.u[:, 1]) && isequal(r2.u[:, 3], s.u[:, 2])
        xs = collect(0.0:3.0)
        u = [SVector(i == 2 && j == 2 ? NaN : xi + 10yj) for (i, xi) in enumerate(xs), (j, yj) in enumerate(xs)]
        s2 = create_sim_data((xs, xs), u, create_param_dict(:case => "nan-resample-2d"))
        r3 = resample_eulerian(s2, (7, 7))
        @test [isnan(first(w)) for w in r3.u] == [2 <= i <= 4 && 2 <= j <= 4 for i in 1:7, j in 1:7]   # 9 of 49
        @test first(r3.u[5, 1]) == 2 && first(r3.u[1, 5]) == 20 && first(r3.u[6, 6]) ≈ 27.5
        # a knot that is 0 up to round-off (computed as x0 + i * dx) still counts as the new node 0
        xr = [-0.3 + i * 0.1 for i in 0:6]
        @test xr[4] != 0 && abs(xr[4]) < 1e-15
        s3 = create_sim_data(xr, [SVector(i == 3 ? NaN : Float64(i)) for i in 1:7], create_param_dict(:case => "nan-resample-roundoff"))
        r4 = resample_eulerian(s3, (13,))
        @test first(r4.u[7]) == 4 && [isnan(first(w)) for w in r4.u] == [4 <= i <= 6 for i in 1:13]
    end

    @testset "The scatter radius of each time slice comes from its own snapshot" begin
        g = range(0.0, 1.0, length = 40)
        pts = vec([SVector(a, b) for a in g, b in g])
        stepf(p) = p[1] < 0.5 ? 0.0 : 1.0
        corners = [SVector(0.0, 0.0), SVector(1.0, 0.0), SVector(0.0, 1.0), SVector(1.0, 1.0)]
        t = [0.0, 1.0]
        la = create_sim_data([pts, pts], [stepf.(pts), stepf.(pts)], t, create_param_dict(:case => "radius-A"))
        lb = create_sim_data([corners, pts], [stepf.(corners), stepf.(pts)], t, create_param_dict(:case => "radius-B"))
        ea, eb = convert_to_eulerian(la, (33, 33, 2)), convert_to_eulerian(lb, (33, 33, 2))
        # the t = 1 slice is the same whatever the particle count at t = 0
        @test isequal(ea.u[:, :, 2], eb.u[:, :, 2])
        @test first(eb.u[1, 17, 2]) == 0 && first(eb.u[33, 17, 2]) == 1
    end

    @testset "A scatter axis with one node adds no length to the radius" begin
        N, M = 100, 73
        xs = [(p - 0.5) / N for p in 1:N]
        t = [0.0, 1.0]
        # the same particles as 1-D data and on the line y = 0 of a plane (no extent in y: resolution 1 there)
        line(xv, f, case) = (create_sim_data([[SVector(x) for x in xv] for _ in t], [f.(xv) for _ in t], t,
                                             create_param_dict(:case => case)),
                             create_sim_data([[SVector(x, 0.0) for x in xv] for _ in t], [f.(xv) for _ in t], t,
                                             create_param_dict(:case => case * "-2d")))
        l1, l2 = line(xs, x -> x < 0.5 ? 0.0 : 1.0, "singleton-step")
        v1 = first.(convert_to_eulerian(l1, (M, 2)).u[:, 1])
        v2 = first.(convert_to_eulerian(l2, (M, 1, 2)).u[:, 1, 1])
        @test v2 ≈ v1
        g1, g2 = line([x for x in xs if !(0.3 < x < 0.7)], x -> 1.0, "singleton-gap")   # a gap without particles
        n1 = count(isnan, first.(convert_to_eulerian(g1, (M, 2)).u[:, 1]))
        n2 = count(isnan, first.(convert_to_eulerian(g2, (M, 1, 2)).u[:, 1, 1]))
        @test n1 == 27 && n2 == n1                      # empty cells are NaN in both
    end
end

@testset "Data health checking" begin
    sim_E = load_sim_data(PARAMS_CONV)
    df_E = check_data(sim_E)
    @test df_E isa DataFrame && size(df_E, 1) == 1
    @test names(df_E) == ["Time", "C1_Min", "C1_Max", "C1_Mean", "C1_NaNs"]
    @test df_E.C1_NaNs[1] == 0.0
    df_steps = check_data(sim_E; per_step = true)
    @test size(df_steps, 1) == size(sim_E.u, 2) && df_steps.Time == sim_E.axes[2]

    sim_L = load_sim_data(PARAMS_CONV, Val(:lagrangian))
    df_L = check_data(sim_L)
    @test df_L isa DataFrame && size(df_L, 1) == length(sim_L.t)
end

@testset "Data management: deletion" begin
    delete_params = create_param_dict(:N => 9, :scheme => "upwind", :cfl => 0.5, :test_flag => "delete_me")
    keep_params = create_param_dict(:N => 9, :scheme => "upwind", :cfl => 0.5, :test_flag => "keep_me")
    save_sim_data(advection_solver_1d(delete_params); overwrite = true)
    save_sim_data(advection_solver_1d(keep_params); overwrite = true)
    @test does_sim_data_exist(delete_params) && does_sim_data_exist(keep_params)

    # find_sim_data: any subset of the parameters, string or symbol keys, newest first
    found = find_sim_data(Dict("test_flag" => "delete_me"); verbose = false)
    @test found == [get_file_name(delete_params)]
    found_n = find_sim_data(Dict(:N => 9, :scheme => "upwind"); verbose = false)
    @test Set(found_n) ⊇ Set([get_file_name(delete_params), get_file_name(keep_params)])
    @test issorted(mtime.(found_n); rev = true)
    @test isempty(find_sim_data(Dict(:N => 9, :test_flag => "no such flag"); verbose = false))
    @test length(find_sim_data(Dict(); verbose = false)) == length(PDEStudioCore._data_files())
    io = IOBuffer()
    @test find_sim_data(Dict(:test_flag => "delete_me"); io = io) == found
    listing = String(take!(io))
    @test startswith(listing, "1 data file with test_flag = delete_me:")
    @test occursin(basename(found[1]), listing) && occursin("N = 9", listing) && !occursin("test_flag", split(listing, '\n')[2])
    io = IOBuffer(); find_sim_data(Dict(:N => -1); io = io)
    @test startswith(String(take!(io)), "0 data files with N = -1.")

    @test_throws ArgumentError delete_sim_data(Dict())  # would match every file
    @test length(delete_sim_data(Dict(:test_flag => "delete_me"); dry_run = true)) == 1
    @test does_sim_data_exist(delete_params)

    deleted = delete_sim_data(Dict(:N => 9, :test_flag => "delete_me"))
    @test length(deleted) == 1
    @test !does_sim_data_exist(delete_params) && does_sim_data_exist(keep_params)
end

@testset "Data management: import" begin
    params_target = create_param_dict(:N => 10, :scheme => "upwind", :cfl => 0.5, :target => true, :obsolete => "delete_me")
    params_ignore = create_param_dict(:N => 11, :scheme => "upwind", :cfl => 0.5, :target => false, :obsolete => "keep_me")
    save_sim_data(advection_solver_1d(params_target); overwrite = true)
    save_sim_data(advection_solver_1d(params_ignore); overwrite = true)
    file_target_old = get_file_name(params_target)
    file_ignore_old = get_file_name(params_ignore)

    # the source must lie outside the data folder (and not contain it)
    data = joinpath(get_save_path(), "data")
    @test_throws r"overlap" import_sim_data(data)
    @test_throws r"overlap" import_sim_data(file_target_old)
    @test_throws r"overlap" import_sim_data(get_save_path())

    # an unused key dropped: the run is stored under the remaining parameters, everything else as it was
    moved = mktempdir()
    mv(file_target_old, joinpath(moved, basename(file_target_old)))
    mv(file_ignore_old, joinpath(moved, basename(file_ignore_old)))
    imported = import_sim_data(moved; filter_pairs = Dict(:target => true), remove_keys = [:obsolete])
    @test length(imported) == 1 && first(imported[1]) == joinpath(moved, basename(file_target_old))
    @test isfile(first(imported[1])) && !does_sim_data_exist(params_target) && !does_sim_data_exist(params_ignore)

    params_new = create_param_dict(:N => 10, :scheme => "upwind", :cfl => 0.5, :target => true)
    @test does_sim_data_exist(params_new) && last(imported[1]) == get_file_name(params_new)
    sim_imported = load_sim_data(params_new)
    @test !haskey(sim_imported.params, :obsolete) && sim_imported.params[:target] == true
    @test isempty(import_sim_data(moved; filter_pairs = Dict(:target => true), remove_keys = [:obsolete]))   # (stored already)
    @test_throws MethodError import_sim_data(moved; prompt_keys = [:N])   # (removed in 0.9: rerun the solver instead)
    @test_throws MethodError import_sim_data(moved; overwrite = true)
    # A symlink is read through: the copy is a regular file, the link and its target stay as they are
    p_link = create_param_dict(:N => 12, :scheme => "upwind", :cfl => 0.5, :obsolete => "x", :test_mode => "link")
    save_sim_data(advection_solver_1d(p_link); overwrite = true)
    outside = mktempdir()
    target = joinpath(outside, "target.jld2")
    mv(get_file_name(p_link), target)
    linked = joinpath(outside, "link.jld2")
    symlink(target, linked)
    @test length(import_sim_data(linked; remove_keys = [:obsolete])) == 1
    @test isfile(target) && islink(linked)
    p_new = create_param_dict(:N => 12, :scheme => "upwind", :cfl => 0.5, :test_mode => "link")
    @test does_sim_data_exist(p_new) && !islink(get_file_name(p_new))
    @test !does_sim_data_exist(p_link)
    @test only(import_sim_data(linked)) == (linked => PDEStudioCore._hash_path(calculate_hash(p_link)))   # (a byte copy)
    @test does_sim_data_exist(p_link) && !islink(get_file_name(p_link))
    @test_throws ArgumentError import_sim_data(joinpath(outside, "missing"))
end

@testset "Stored data info without loading" begin
    sim = load_sim_data(PARAMS_CONV)
    info = get_sim_data_info(PARAMS_CONV)
    @test info.kind === :eulerian && info.shape == size(sim.u) && info.dim_keys == sim.domain.dim_keys
    @test info.time_dim === :t && info.n_steps == length(sim.axes[end]) && info.path == get_file_name(PARAMS_CONV)
    # particles: shape (time steps, particles)
    pl = create_param_dict(:N => 5, :test_mode => "info_lagrangian")
    t = [0.0, 0.5, 1.0]
    save_sim_data(create_sim_data([[SVector(i + ti) for i in 1.0:5.0] for ti in t], [[SVector(1.0) for _ in 1:5] for _ in t],
                                  t, pl); overwrite = true)
    li = get_sim_data_info(pl)
    @test li.kind === :lagrangian && li.shape == (3, 15) && li.time_dim === :t && li.n_steps == 3
    # static grid data
    ps = create_param_dict(:N => 4, :test_mode => "info_static")
    save_sim_data(create_sim_data(collect(0.0:0.25:0.75), [SVector(1.0) for _ in 1:4], ps); overwrite = true)
    si = get_sim_data_info(ps)
    @test si.kind === :eulerian && si.time_dim === nothing && si.n_steps == 0 && si.dim_keys == (:x,)
    JLD2 = PDEStudioCore.JLD2
    # the axes this version writes are read without loading the data: also found in a copy without "raw"
    save_sim_data(load_sim_data(PARAMS_CONV); overwrite = true, verbose = false)
    path = get_file_name(PARAMS_CONV)
    JLD2.jldopen(f -> delete!(f, "raw"), path, "a+")
    @test get_sim_data_info(PARAMS_CONV) == info
    @test_throws SimFileNotFoundError get_sim_data_info(create_param_dict(:N => 1, :test_mode => "info_missing"))
end

@testset "Output formatting & manual loading" begin
    params_E = create_param_dict(:N => 25, :scheme => "upwind", :cfl => 0.5, :test_id => "format_E")
    sim_E = advection_solver_1d(params_E)
    save_sim_data(sim_E; overwrite = true)
    sim_L = particle_solver_1d(create_param_dict(:N => 10, :v => 1.5, :test_id => "format_L"))

    @testset "Clean parameter processing & printing" begin
        clean_from_dict = get_clean_params(params_E)
        @test clean_from_dict isa Dict{Symbol, Any} && clean_from_dict == get_clean_params(sim_E)
        @test clean_from_dict[:test_id] == "format_E"
        pipe = Pipe()
        printed = redirect_stdout(pipe) do
            print_clean_params(sim_E)
        end
        close(pipe.in)
        out = read(pipe, String)
        @test printed == clean_from_dict
        @test occursin("Cleaned Parameters", out) && occursin("test_id => format_E", out) && occursin("scheme => upwind", out)
    end

    @testset "REPL display" begin
        out_E = repr("text/plain", sim_E)
        for label in ("ESimData", "Time (T)", "Space", "Grid Size", "Parameters", "Statistics", "Solution")
            @test occursin(label, out_E)
        end
        out_L = repr("text/plain", sim_L)
        for label in ("LSimData", "Time (T)", "Space", "Particles", "Parameters", "Statistics")
            @test occursin(label, out_L)
        end
        @test startswith(repr(sim_E), "ESimData{2, 1, 1, Float64}(25×")
        @test startswith(repr(sim_L), "LSimData{2, 1, 1, Float64}(3 steps")
    end

    @testset "Manual loading by hash prefix" begin
        prefix = calculate_hash(params_E)[1:8]
        entries = load_sim_data(prefix)
        @test entries["raw"] isa ESimData && entries["raw"].params[:test_id] == "format_E"
        @test load_sim_data(prefix; key = "raw") isa ESimData
        # metadata is the dataset's own: any name, it can't clobber the file layout
        save_sim_data(sim_E; overwrite = true, metadata = Dict("raw" => 1, :conv_L => 2, :note => "kept"))
        @test load_sim_data(prefix; key = "raw").metadata[:note] == "kept" && load_sim_data(prefix)["raw"].metadata[:raw] == 1
        @test load_sim_data(prefix)["metadata"][:conv_L] == 2
        PDEStudioCore.JLD2.jldopen(f -> (f["grp/a"] = 1), get_file_name(params_E), "a+")   # (a group of the user's)
        @test load_sim_data(prefix)["grp/a"] == 1
        @test_throws SimFileNotFoundError load_sim_data("00000000000000000")
        @test_throws SimFileNotFoundError load_sim_data("2026-10")  # timestamps are not matched
    end
end

# A type with its own serialization whose reading can fail (a package type whose stored form changed)
struct FragileEntry
    s::String
end
PDEStudioCore.JLD2.writeas(::Type{FragileEntry}) = String
PDEStudioCore.JLD2.wconvert(::Type{String}, x::FragileEntry) = x.s
FRAGILE_FAILS = Ref(false)
PDEStudioCore.JLD2.rconvert(::Type{FragileEntry}, s::String) = FRAGILE_FAILS[] ? error("changed format") : FragileEntry(s)

# Runs `f` with a fresh, empty save path (so tests can look at the whole data directory)
function with_fresh_save_path(f)
    old = get_save_path()
    set_save_path!(mktempdir())
    try
        f()
    finally
        set_save_path!(old)
    end
end

@testset "Data management: file names" begin
    with_fresh_save_path() do
        p = create_param_dict(:N => 8, :test_mode => "index")
        save_sim_data(advection_solver_1d(p); verbose = false)
        file = get_file_name(p)
        h = calculate_hash(p)
        @test basename(file) == h * ".jld2" && PDEStudioCore._filename_hash(basename(file)) == h
        @test PDEStudioCore._filename_hash("2020-01-01_00-00-00_000_" * h * ".jld2") === nothing   # (names of 0.7)
        # files added and removed by others (another process, the shell) are seen at once: a lookup is one path
        rm(file)
        @test !does_sim_data_exist(p) && isempty(PDEStudioCore._data_files())
        save_sim_data(advection_solver_1d(p); verbose = false)
        @test does_sim_data_exist(p) && length(PDEStudioCore._data_files()) == 1
        # a copy under another name isn't part of the store: lookups and listings don't use it
        cp(file, joinpath(dirname(file), "copy.jld2"))
        @test get_file_name(p) == file && find_sim_data(; verbose = false) == [file] && size(sim_data_table(), 1) == 1
        delete_sim_data(Dict(:test_mode => "index"))
        @test !does_sim_data_exist(p) && PDEStudioCore._data_files() == [joinpath(dirname(file), "copy.jld2")]
        @test isempty(find_sim_data(; verbose = false))
        # the stored identity is read once per file version, and the cache is bounded
        cache = PDEStudioCore._STORED_IDENTITY
        foreach(i -> (cache["/nonexistent/$i"] = ((UInt(0), 0, 0.0), nothing)), 1:PDEStudioCore._STORED_MAX)
        save_sim_data(advection_solver_1d(p); verbose = false)
        @test does_sim_data_exist(p) && length(cache) < 10
    end
end

@testset "Data management: file format version" begin
    JLD2 = PDEStudioCore.JLD2
    with_fresh_save_path() do
        p = create_param_dict(:N => 8, :scheme => "upwind", :cfl => 0.5, :sim_func_name => :counting_solver,
                              :test_mode => "format")
        save_sim_data(advection_solver_1d(p); verbose = false)
        path = get_file_name(p)
        @test JLD2.jldopen(f -> f["format_version"], path, "r") == PDEStudioCore._FORMAT_VERSION
        # (files of 0.4 can't be at a name of the store: `import_sim_data` refuses them, see `files of 0.4`)
        @test !isdefined(PDEStudioCore, :upgrade_sim_data)   # (PDEStudioCore 0.6 upgrades such files)
    end
end

@testset "Data management: files of 0.4 aren't read; import reports them" begin
    with_fresh_save_path() do
        dir = joinpath(get_save_path(), "data")
        mkpath(dir)
        fixtures = joinpath(@__DIR__, "fixtures", "v0.4", "data")   # (written by write_fixtures.jl with 0.4.4)
        foreach(f -> cp(joinpath(fixtures, f), joinpath(dir, f)), readdir(fixtures))
        p = create_param_dict(:n => 5, :kind => "eul")
        @test !does_sim_data_exist(p) && size(sim_data_table(), 1) == 0
        @test sort(tidy_sim_data().foreign) == sort(joinpath.(dir, readdir(fixtures)))   # (listed, not deleted)
        r = @test_logs (:warn, r"earlier version of PDEStudioCore \(file format [0-2];") match_mode = :any import_sim_data(fixtures)
        @test isempty(r) && length(readdir(dir)) == 2   # (nothing imported, nothing changed)
    end
end

@testset "Data management: provenance" begin
    JLD2 = PDEStudioCore.JLD2
    meta_of(path) = JLD2.jldopen(PDEStudioCore._file_metadata, path, "r")   # (read without loading the data)
    with_fresh_save_path() do
        p = create_param_dict(:N => 8, :test_mode => "provenance")
        save_sim_data(advection_solver_1d(p); verbose = false)
        prov = meta_of(get_file_name(p))[:provenance]
        @test prov[:pdestudiocore] == string(pkgversion(PDEStudioCore)) && prov[:julia] == string(VERSION)
        @test prov[:host] == gethostname() && prov[:threads] == Threads.nthreads() && !haskey(prov, :solver)
        # data a solver made: the solver and its wall time
        q = create_param_dict(:N => 8, :scheme => "upwind", :cfl => 0.5, :sim_func_name => :advection_solver_1d,
                              :test_mode => "provenance")
        cfg = SimulationConfig(q; postprocess = :keep_post)
        run_all_simulations(cfg)
        path = get_file_name(q)
        prov = meta_of(path)[:provenance]
        @test prov[:solver] == "advection_solver_1d" && prov[:solver_module] == "Main" && !haskey(prov, :solver_version)
        @test prov[:wall_time] isa Float64 && prov[:wall_time] >= 0
        @test load_sim_data(q).metadata[:provenance] == prov   # (the metadata comes with the data)
        # kept by rewrites of the same data (post-processing, statistics), replaced with new data
        run_all_simulations(cfg; calculate_stats = true, force_postprocess = true)
        @test meta_of(get_file_name(q))[:provenance] == prov
        # ... also when the same data is saved again by hand (e.g. after add_stat!)
        sim = load_sim_data(q)
        add_stat!(sim, :extra, 1.0, Symbol[])
        save_sim_data(sim; overwrite = true, verbose = false)
        @test (m = meta_of(get_file_name(q)); (m[:provenance], collect(keys(m[:postprocessed])))) == (prov, [:keep_post])
        @test run_all_simulations(cfg).postprocessing == Dict(:ran => 1)   # (a statistic added above it: runs again)
        # ... but the same solution recomputed without the statistics of the file keeps only the provenance (the
        # statistic records describe the statistics of the dataset they are in: it has none, so the post-processor runs)
        save_sim_data(advection_solver_1d(q); overwrite = true, verbose = false)
        @test (m = meta_of(get_file_name(q)); (m[:provenance], haskey(m, :postprocessed))) == (prov, false)
        @test run_all_simulations(cfg).postprocessing == Dict(:ran => 1)
        # (functions, callable objects and types are named in the provenance)
        @test PDEStudioCore._func_name.((advection_solver_1d, scaled_solver, ScaledSolver)) ==
              ("advection_solver_1d", "ScaledSolver", "ScaledSolver")
        run_all_simulations(cfg; force_overwrite = true)
        @test meta_of(get_file_name(q))[:provenance][:created] != prov[:created]
        # new data saved by hand: a new provenance, no record
        sim = advection_solver_1d(q)
        sim.u[1] = SVector(5.0)
        save_sim_data(sim; overwrite = true, verbose = false)
        @test (m = meta_of(get_file_name(q)); (haskey(m[:provenance], :solver), haskey(m, :postprocessed))) == (false, false)
        # a file calculate_all_stats! writes has a provenance, too
        r = create_param_dict(:N => 8, :test_mode => "provenance-stats")
        calculate_all_stats!(advection_solver_1d(r))
        @test haskey(meta_of(get_file_name(r))[:provenance], :pdestudiocore)
        # entries of the layout and the record are reserved
        # metadata of your own (a solver's, or given when saving) is saved with the data, and it is no statistic
        m = create_param_dict(:N => 8, :test_mode => "own-metadata")
        @test create_sim_data(collect(0.0:0.5:1.0), [1.0, 2.0, 3.0], m; metadata = Dict("a" => 1)).metadata == Dict(:a => 1)
        d = advection_solver_1d(m)
        d.metadata = Dict("iterations" => 12)   # (Symbol keys, a copy)
        @test d.metadata == Dict(:iterations => 12)
        save_sim_data(d; verbose = false, metadata = Dict(:converged => true))
        back = load_sim_data(m)
        @test back.metadata[:iterations] == 12 && back.metadata[:converged] && haskey(back.metadata, :provenance)
        @test !haskey(back.stats, :iterations) && !(:iterations in PDEStudioCore._stored_stat_keys(get_file_name(m)))
        @test isempty(JLD2.jldopen(f -> f["raw"].metadata, get_file_name(m), "r"))   # (stored once, as "metadata")
        @test convert_to_lagrangian(back).metadata[:iterations] == 12   # (conversions carry it)
        @test isempty(PDEStudioCore._without_metadata(back).metadata) && back.metadata[:iterations] == 12   # (what is stored)
        # an entry removed from the metadata stays removed; a recomputed dataset keeps the pipeline's entries
        prov_m = back.metadata[:provenance]
        delete!(back.metadata, :converged)
        save_sim_data(back; overwrite = true, verbose = false)
        @test !haskey(load_sim_data(m).metadata, :converged)
        save_sim_data(advection_solver_1d(m); overwrite = true, verbose = false)
        @test load_sim_data(m).metadata == Dict(:provenance => prov_m)
        # an entry written next to the data with JLD2 is kept, also with a metadata entry of the same name
        JLD2.jldopen(f -> (f["provenance"] = "an entry"), get_file_name(m), "a+")
        d_m = load_sim_data(m)
        add_stat!(d_m, :extra, 1.0, Symbol[])
        save_sim_data(d_m; overwrite = true, verbose = false)
        @test JLD2.jldopen(f -> f["provenance"], get_file_name(m), "r") == "an entry" && load_sim_data(m).metadata[:provenance] == prov_m
        # metadata that can't be read: the data loads without it (with a warning), nothing replaces it
        d_m = load_sim_data(m)
        d_m.metadata[:fragile] = FragileEntry("x")
        save_sim_data(d_m; overwrite = true, verbose = false)
        FRAGILE_FAILS[] = true
        @test isempty((@test_logs (:warn, r"metadata of .* can't be read") load_sim_data(m)).metadata)
        @test_throws ErrorException PDEStudioCore._update_metadata!(get_file_name(m), :note => 1)
        FRAGILE_FAILS[] = false
        @test load_sim_data(m).metadata[:fragile] == FragileEntry("x")
        # new data from a solver: its own metadata, the pipeline's entries replace those of the same name
        run_smart_simulation(advection_solver_1d, m; force_overwrite = true, metadata = Dict(:provenance => 1, :tag => "x"))
        md = load_sim_data(m).metadata
        @test md[:provenance] isa AbstractDict && md[:tag] == "x" && !haskey(md, :iterations)
        # the git commit, read from the repository's files
        repo = mktempdir()
        sha = "0123456789abcdef0123456789abcdef01234567"
        mkpath(joinpath(repo, ".git", "refs", "heads")); mkpath(joinpath(repo, "sub", "dir"))
        write(joinpath(repo, ".git", "HEAD"), "ref: refs/heads/main\n")
        write(joinpath(repo, ".git", "refs", "heads", "main"), sha * "\n")
        @test PDEStudioCore._git_commit(joinpath(repo, "sub", "dir")) == sha
        rm(joinpath(repo, ".git", "refs", "heads", "main"))
        write(joinpath(repo, ".git", "packed-refs"), "# pack-refs with: peeled\n$sha refs/heads/main\n")
        @test PDEStudioCore._git_commit(repo) == sha
        write(joinpath(repo, ".git", "HEAD"), reverse(sha) * "\n")   # detached
        @test PDEStudioCore._git_commit(repo) == reverse(sha)
        # a worktree: ".git" is a file pointing to its git dir, which shares the refs of the main repository
        wt = mktempdir()
        wtgit = joinpath(repo, ".git", "worktrees", "wt")
        mkpath(wtgit)
        write(joinpath(wtgit, "HEAD"), "ref: refs/heads/main\n"); write(joinpath(wtgit, "commondir"), "../..\n")
        write(joinpath(wt, ".git"), "gitdir: $wtgit\n")
        @test PDEStudioCore._git_commit(wt) == sha
    end
end

@testset "Data management: tidy and table" begin
    with_fresh_save_path() do
        @test tidy_sim_data() == (temp_files = String[], foreign = String[])
        t = sim_data_table()
        @test size(t, 1) == 0 && names(t)[1:3] == ["file", "created", "size_mb"]
        p = create_param_dict(:N => 8, :scheme => "upwind", :cfl => 0.5, :sim_func_name => :advection_solver_1d,
                              :test_mode => "tidy")
        run_all_simulations(SimulationConfig(p; varied = Dict(:N => [8, 9]), postprocess = :count_post); calculate_stats = true)
        file = get_file_name(p)
        dir = dirname(file)
        older = joinpath(dir, "2020-01-01_00-00-00_000_" * calculate_hash(p) * ".jld2")   # (a copy under an old name)
        cp(file, older); touch(file)
        tmp = PDEStudioCore._tmp_path(file)
        write(tmp, "an unfinished write")
        write(joinpath(dir, "notes.tmp"), "not ours")
        # unfinished writes are removed once they are old enough; files under other names are listed only
        @test tidy_sim_data(dry_run = true) == (temp_files = String[], foreign = [older])
        @test tidy_sim_data(dry_run = true, min_tmp_age = 0) == (temp_files = [tmp], foreign = [older])
        @test isfile(older) && isfile(tmp)

        # the table: one row per run, most recently written first
        t = sim_data_table()
        @test size(t, 1) == 2 && issorted(mtime.(joinpath.(dir, t.file)); rev = true) && all(==(:eulerian), t.kind)
        @test all(c -> c isa PDEStudioCore.DateTime && abs(c - PDEStudioCore.now()) < PDEStudioCore.Minute(10), t.created)
        @test t.shape[only(findall(==(basename(file)), t.file))] == size(load_sim_data(p).u)
        @test all(==(PDEStudioCore._FORMAT_VERSION), t.format_version)
        @test all(s -> :mass in s, t.stats) && all(==("count_post"), t.postprocessed) && all(==("advection_solver_1d"), t.solver)
        @test all(x -> x isa Float64, t.wall_time) && sort(unique(t.N)) == [8, 9] && all(==("tidy"), t.test_mode)
        @test size(sim_data_table(Dict(:N => 9)), 1) == 1
        save_sim_data(advection_solver_1d(create_param_dict(:N => 5, :M => 3, :test_mode => "table", :file => "mesh.msh",
                                                       :param_file => "other.cfg"));
                      verbose = false)
        t = sim_data_table()
        @test t.param_param_file[1] == "mesh.msh" && t.param_file[1] == "other.cfg" && endswith(t.file[1], ".jld2")
        @test all(ismissing, t.param_file[2:end])
        @test size(t, 1) == 3 && ismissing(t.wall_time[1]) && ismissing(t.postprocessed[1]) && ismissing(t.solver[1])
        @test t.M[1] == 3 && all(ismissing, t.M[2:end]) && ismissing(t.scheme[1])

        removed = tidy_sim_data(min_tmp_age = 0)
        @test removed == (temp_files = [tmp], foreign = [older])
        @test isfile(older) && !isfile(tmp) && isfile(joinpath(dir, "notes.tmp")) && does_sim_data_exist(p)
        @test size(sim_data_table(), 1) == 3
    end
end
