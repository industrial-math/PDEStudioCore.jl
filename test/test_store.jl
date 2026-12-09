# The store and its contract (docs/src/data.md, "3. Storage Layout"): one file per run under the hash of its
# parameters; a file is only taken for, and replaced by, the run its name stands for; data is only written to its own
# name, atomically; the store keeps no symbolic links; an import only reads its source, which lies outside the data
# folder; data is floating point. The cases of the reviews of 2026-11-23/24 (reviews/) that are within the contract are
# kept here, grouped by rule.
st_params(v) = create_param_dict(:k => v)
st_data(p, v) = create_sim_data([0.0, 1.0], fill(Float64(v), 2), p)
st_save(p, v; kw...) = save_sim_data(st_data(p, v); verbose = false, kw...)
st_stored(path) = PDEStudioCore.JLD2.jldopen(f -> (f["params"][:k], f["raw"].u[1][1]), path, "r")
st_fresh() = (root = mktempdir(); set_save_path!(root); joinpath(root, "data"))
st_name(p) = PDEStudioCore._hash_path(calculate_hash(p))
st_snapshot(dir) = Dict(relpath(joinpath(r, f), dir) => (islink(joinpath(r, f)) ? readlink(joinpath(r, f)) : read(joinpath(r, f)))
                        for (r, _, fs) in walkdir(dir) for f in fs)
st_case(k) = create_param_dict(:sim_func_name => :st_solver, :k => k)
st_solver(p) = create_sim_data([0.0, 1.0], fill(Float64(p[:k]), 2), p)
st_diag_solver(p) = (d = st_solver(p); add_stat!(d, :iterations, 23.0, Symbol[]); d)   # (a solver diagnostic)
st_double_reference(p) = _ -> 2 * p[:k]
const ST_MARKS = Ref(0)
st_mark(data) = (ST_MARKS[] += 1; add_stat!(data, :marked, 1.0, Symbol[]); true)   # (adds a statistic, keeps u)
st_moving_post(data) = (data.params[:k] = 2; true)
st_popping_reference(p) = (pop!(p, :offset); _ -> 0.0)   # (a reference factory that takes its parameter out)

struct StCalibration
    value::Int
end
const ST_WRITE = Ref(true)   # (a type whose stored form reads, but can't be written in this session)
PDEStudioCore.JLD2.writeas(::Type{StCalibration}) = Int
PDEStudioCore.JLD2.wconvert(::Type{Int}, x::StCalibration) = ST_WRITE[] ? x.value : error("calibration writer unavailable")
PDEStudioCore.JLD2.rconvert(::Type{StCalibration}, x::Int) = StCalibration(x)

@testset "Store: a file is only taken for, and replaced by, its run" begin
    # a file replaced with its modification time kept is read again
    st_fresh()
    a = st_save(st_params("A"), 10)
    b = st_save(st_params("B"), 20)
    Sys.islinux() && run(`touch -r $a $b`)
    @test get_file_name(st_params("A")) == a   # (warms the cache)
    mv(b, a; force = true)
    @test st_stored(a) == ("B", 20.0) && !does_sim_data_exist(st_params("A"))
    @test_throws r"other parameters" st_save(st_params("A"), 30; overwrite = true)
    @test st_stored(a) == ("B", 20.0)
    # `true` is not `1`
    st_fresh()
    mv(st_save(st_params(true), 20), st_name(st_params(1)))
    @test calculate_hash(st_params(true)) != calculate_hash(st_params(1)) && isnothing(PDEStudioCore._find_file(st_params(1)))
    @test_throws r"other parameters" st_save(st_params(1), 30; overwrite = true)
    @test st_stored(st_name(st_params(1))) == (true, 20.0)
end

if Sys.isunix()
    @testset "Store: no symbolic links" begin
        dir = st_fresh()
        p = st_params("run")
        dest = st_save(p, 7)
        external = joinpath(mktempdir(), "external.jld2")
        mv(dest, external)
        symlink(external, dest)
        # a link at a run's name is never taken for the run, written through or replaced
        @test !does_sim_data_exist(p) && isempty(find_sim_data(; verbose = false)) && size(sim_data_table(), 1) == 0
        @test_throws r"symbolic link" st_save(p, 9; overwrite = true)
        @test islink(dest) && st_stored(external) == ("run", 7.0)
        @test tidy_sim_data().foreign == [dest]
        src = joinpath(mktempdir(), "run.jld2")
        cp(external, src)
        @test isempty(@test_logs (:warn, r"symbolic link") match_mode = :any import_sim_data(src)) && islink(dest)
        @test_throws r"symbolic link" PDEStudioCore._set_key!(dest, "evaluated_with_reference", true)
        # also one whose target is missing
        rm(dest)
        symlink(joinpath(dir, "separate-mount.jld2"), dest)
        @test_throws r"symbolic link" st_save(p, 7)
        @test islink(dest) && !ispath(joinpath(dir, "separate-mount.jld2"))
    end
end

@testset "Store: tidy never deletes data" begin
    dir = st_fresh()
    original = st_save(st_params("A"), 10)
    wrong = joinpath(dir, "z_" * calculate_hash(st_params("A")) * ".jld2")   # (another run under A's hash)
    mv(st_save(st_params("B"), 20), wrong)
    partial = joinpath(dir, "1"^64 * ".jld2")                                # (a copy without its dataset)
    cp(original, partial)
    PDEStudioCore.JLD2.jldopen(f -> delete!(f, "raw"), partial, "a+")
    Sys.islinux() && run(`touch -d "2020-01-01" $original`)                # (the complete file is the oldest)
    tmp = PDEStudioCore._tmp_path(original)
    write(tmp, "an unfinished write")
    result = tidy_sim_data(min_tmp_age = 0)
    @test sort(result.foreign) == sort([wrong, partial]) && result.temp_files == [tmp] && !ispath(tmp)
    @test isfile(original) && isfile(wrong) && isfile(partial) && st_stored(get_file_name(st_params("A"))) == ("A", 10.0)
    @test !does_sim_data_exist(st_params("B"))   # (B is under another name: move it out and import it)
end

@testset "Store: filters tell values apart like the hash" begin
    st_fresh()
    a, b, c = st_save(st_params(1), 7), st_save(st_params(true), 9), st_save(st_params(1.0), 8)
    @test find_sim_data(Dict(:k => 1); verbose = false) == [a] && delete_sim_data(Dict(:k => 1); dry_run = true) == [a]
    @test find_sim_data(Dict(:k => true); verbose = false) == [b] && find_sim_data(Dict("k" => 1.0); verbose = false) == [c]
    @test size(sim_data_table(Dict(:k => 1)), 1) == 1
    src = mktempdir()
    foreach(f -> cp(f, joinpath(src, basename(f))), (a, b, c))
    st_fresh()
    @test last.(import_sim_data(src; filter_pairs = Dict(:k => 1))) == [st_name(st_params(1))]
    @test delete_sim_data(Dict(:k => 1)) == [st_name(st_params(1))] && isempty(find_sim_data(; verbose = false))
end

@testset "Store: a top-level nothing is a valid filter value" begin
    st_fresh()
    a, b = st_save(st_params(nothing), 7), st_save(st_params(1), 9)
    @test find_sim_data(Dict(:k => nothing); verbose = false) == [a]
    @test size(sim_data_table(Dict(:k => nothing)), 1) == 1
    @test delete_sim_data(Dict(:k => nothing); dry_run = true) == [a]
    src = mktempdir()
    foreach(f -> cp(f, joinpath(src, basename(f))), (a, b))
    st_fresh()
    @test last.(import_sim_data(src; filter_pairs = Dict(:k => nothing))) == [st_name(st_params(nothing))]
    @test delete_sim_data(Dict(:k => nothing)) == [st_name(st_params(nothing))]
end

@testset "Import: the source is only read, and lies outside the data folder" begin
    dir = st_fresh()
    stored = st_save(st_params("stored"), 1)
    @test_throws r"overlap" import_sim_data(dir)
    @test_throws r"overlap" import_sim_data(stored)
    @test_throws r"overlap" import_sim_data(get_save_path())
    mkpath(joinpath(dir, "sub"))
    @test_throws r"overlap" import_sim_data(joinpath(dir, "sub"))
    @test_throws MethodError import_sim_data(mktempdir(); prompt_keys = [:k])   # (removed: rerun the solver instead)
    @test_throws MethodError import_sim_data(mktempdir(); overwrite = true)
    # long names; a link next to its target (one run); links read where they are; a filter changes nothing
    src = mktempdir()
    mv(st_save(st_params("short"), 1), joinpath(src, "a_" * "0"^64 * ".jld2"))
    mv(st_save(st_params("long"), 2), joinpath(src, "z"^182 * "_" * "1"^64 * ".jld2"))   # (252 bytes)
    both = create_param_dict(:k => "target", :obsolete => 1)
    mv(st_save(both, 20), joinpath(src, "m_target.jld2"))
    Sys.isunix() && symlink("m_target.jld2", joinpath(src, "m_link.jld2"))
    outer = mktempdir()
    mv(st_save(create_param_dict(:k => "shared", :obsolete => 1), 5), joinpath(outer, "shared.jld2"))
    Sys.isunix() && symlink(joinpath("..", basename(outer), "shared.jld2"), joinpath(src, "relative.jld2"))
    before, before_outer = st_snapshot(src), st_snapshot(outer)
    @test isempty(import_sim_data(src; filter_pairs = Dict(:k => "unmatched"))) && st_snapshot(src) == before
    imported = import_sim_data(src; remove_keys = [:obsolete])
    @test length(imported) == (Sys.isunix() ? 4 : 3) && st_snapshot(src) == before && st_snapshot(outer) == before_outer
    @test st_stored(get_file_name(st_params("short"))) == ("short", 1.0) && st_stored(get_file_name(st_params("long"))) == ("long", 2.0)
    @test st_stored(get_file_name(st_params("target"))) == ("target", 20.0)
    Sys.isunix() && @test st_stored(get_file_name(st_params("shared"))) == ("shared", 5.0)
    @test !any(f -> endswith(f, ".tmp"), readdir(dirname(get_file_name(st_params("short")))))
    @test isempty(import_sim_data(src; remove_keys = [:obsolete]))   # (stored already)
    # an interrupted import leaves at most a temporary file: the retry imports, tidy removes it
    st_fresh()
    src = mktempdir()
    old = joinpath(src, "2026-01-01_00-00-00_000_" * "2"^64 * ".jld2")
    mv(st_save(st_params("only"), 4), old)
    tmp = PDEStudioCore._tmp_path(st_name(st_params("only")))
    write(tmp, "half a file")
    @test length(import_sim_data(src)) == 1 && st_stored(get_file_name(st_params("only"))) == ("only", 4.0)
    @test tidy_sim_data(min_tmp_age = 0).temp_files == [tmp] && isfile(old)
end

@testset "Import: what is installed is checked" begin
    corrupt!(path) = PDEStudioCore.JLD2.jldopen(f -> (delete!(f, "raw"); f["raw"] = "not a simulation dataset"), path, "a+")
    st_fresh()
    good = st_save(st_params("run"), 7)
    src = mktempdir()
    bad = joinpath(src, "bad.jld2")
    cp(good, bad)
    corrupt!(bad)
    other = joinpath(src, "other.jld2")   # (a dataset of other parameters than the file says)
    cp(good, other)
    PDEStudioCore.JLD2.jldopen(f -> (delete!(f, "params"); f["params"] = st_params("else")), other, "a+")
    st_fresh()
    imported = @test_logs (:warn, r"no dataset") (:warn, r"other parameters than the file") match_mode = :any import_sim_data(src)
    @test isempty(imported) && isempty(find_sim_data(; verbose = false))
    # a filter excludes a run before its dataset is read
    @test isempty(@test_logs min_level = Base.CoreLogging.Warn import_sim_data(bad; filter_pairs = Dict(:k => "unmatched")))
    # nothing at a destination is replaced: neither a stored file of the parameters that isn't a usable run, nor a
    # file of other parameters
    p = st_params("retry")
    dest = st_save(p, 7)
    complete = joinpath(mktempdir(), "complete.jld2")
    cp(dest, complete)
    PDEStudioCore.JLD2.jldopen(f -> delete!(f, "raw"), dest, "a+")
    @test !does_sim_data_exist(p)
    @test isempty(@test_logs (:warn, r"isn't a usable run") match_mode = :any import_sim_data(complete))
    @test !does_sim_data_exist(p) && !PDEStudioCore.JLD2.jldopen(f -> haskey(f, "raw"), dest, "r")
    rm(dest)
    @test length(import_sim_data(complete)) == 1 && does_sim_data_exist(p) && st_stored(dest) == ("retry", 7.0)
    run_c = joinpath(mktempdir(), "run_c.jld2")
    st_fresh(); cp(st_save(st_params("C"), 3), run_c)
    mv(st_save(st_params("B"), 20), st_name(st_params("C")); force = true)   # (B's data under C's name)
    @test isempty(@test_logs (:warn, r"other parameters") match_mode = :any import_sim_data(run_c))
    @test st_stored(st_name(st_params("C"))) == ("B", 20.0)
    # a data folder that isn't a directory fails each import, not the batch
    st_fresh()
    external = joinpath(mktempdir(), "run.jld2")
    mv(st_save(st_params("first"), 7), external)
    data = joinpath(get_save_path(), "data")
    rm(data; recursive = true)
    write(data, "store path occupied by a regular file")
    @test isempty(@test_logs (:warn, r"Not imported") match_mode = :any import_sim_data(external)) && isfile(external)
    st_fresh()   # (later tests save to the save path)
end

@testset "Import: removed keys keep the data and its records" begin
    st_fresh()
    a = create_param_dict(:sim_func_name => :st_diag_solver, :k => 1, :obsolete => "x")
    b = create_param_dict(:sim_func_name => :st_diag_solver, :k => 1)
    cfg(p) = SimulationConfig(p; reference = :st_double_reference, postprocess = :st_mark)
    ST_MARKS[] = 0
    run_all_simulations(cfg(a); calculate_stats = true)
    d = load_sim_data(a)
    @test d.stats[:l1error][1] == 2.0 && d.stats[:marked][1] == 1.0 && ST_MARKS[] == 1   # (|1 - 2| twice)
    moved = mktempdir()
    mv(get_file_name(a), joinpath(moved, "a.jld2"))
    @test length(import_sim_data(moved; remove_keys = [:obsolete])) == 1
    d = load_sim_data(b)
    @test d.stats[:l1error][1] == 2.0 && d.stats[:iterations][1] == 23.0 && d.stats[:marked][1] == 1.0 && haskey(d.metadata, :postprocessed)
    @test stat_layer(d, :l1error) === :reference && stat_layer(d, :marked) === :postprocess && stat_layer(d, :iterations) === :simulation
    s = run_all_simulations(cfg(b); calculate_stats = true)   # (nothing to do: not solved, evaluated or post-processed again)
    @test isempty(s.ran) && get(s.stats, :ran, 0) == 0 && get(s.postprocessing, :ran, 0) == 0 && ST_MARKS[] == 1
end

@testset "Rewrites keep every entry, or fail" begin
    JLD2 = PDEStudioCore.JLD2
    # an entry that can't be written again fails the rewrite; the file stays as it was
    st_fresh()
    p = st_params("calibrated")
    data = st_data(p, 1)
    path = save_sim_data(data; verbose = false)
    JLD2.jldopen(f -> (f["calibration"] = StCalibration(47)), path, "a+")
    before = read(path)
    ST_WRITE[] = false
    data.metadata[:units] = "K"
    try
        @test_throws r"entry 'calibration'.*can't be carried over"s save_sim_data(data; overwrite = true, verbose = false)
    finally
        ST_WRITE[] = true
    end
    @test read(path) == before && !any(f -> endswith(f, ".tmp"), readdir(dirname(path)))
    @test JLD2.jldopen(f -> f["calibration"].value, path, "r") == 47
    # attributes of datasets and groups (also empty ones) are kept
    st_fresh()
    p = st_params("entries")
    d = st_data(p, 1)
    path = save_sim_data(d; verbose = false)
    JLD2.jldopen(path, "a+") do f
        ds = JLD2.create_dataset(f, "calibration")
        JLD2.add_attribute(ds, "units", "kelvin")
        JLD2.write_dataset(ds, 47)
        JLD2.Group(f, "pending_measurements")
        nested = JLD2.create_dataset(JLD2.Group(JLD2.Group(f, "outer"), "inner"), "x")
        JLD2.add_attribute(nested, "a", 1.5)
        JLD2.write_dataset(nested, [1, 2])
    end
    d.metadata[:note] = "completed"
    save_sim_data(d; overwrite = true, verbose = false)
    JLD2.jldopen(path, "r") do f
        @test f["calibration"] == 47 && JLD2.attributes(JLD2.get_dataset(f, "calibration"))["units"] == "kelvin"
        @test haskey(f, "pending_measurements") && isempty(keys(f["pending_measurements"]))
        @test f["outer/inner/x"] == [1, 2] && JLD2.attributes(JLD2.get_dataset(f["outer"]["inner"], "x"))["a"] == 1.5
    end
    @test load_sim_data(p).metadata[:note] == "completed"
end

@testset "Callbacks can't redirect a save to another run" begin
    # a post-processor that changes the parameters fails
    st_fresh()
    a, b = st_case(1), st_case(2)
    save_sim_data(st_solver(b); verbose = false)
    s = run_all_simulations(SimulationConfig(a; postprocess = :st_moving_post))
    @test s.postprocessing[:failed] == 1 && occursin("changed the parameters", last(only(s.postprocessing_failed)))
    @test load_sim_data(b).u[1][1] == 2.0 && load_sim_data(a).u[1][1] == 1.0 && !haskey(load_sim_data(a).metadata, :postprocessed)
    # a reference factory gets a copy of the task
    st_fresh()
    p = create_param_dict(:sim_func_name => :st_solver, :k => 10, :offset => 5)
    other = create_param_dict(:sim_func_name => :st_solver, :k => 10)
    save_sim_data(create_sim_data([0.0, 1.0], [80.0, 80.0], other); verbose = false)
    s = run_all_simulations(SimulationConfig(p; reference = :st_popping_reference, postprocess = :st_mark); calculate_stats = true)
    @test haskey(load_sim_data(p).stats, :marked) && !haskey(load_sim_data(other).stats, :marked)
    @test load_sim_data(other).u[1][1] == 80.0 && haskey(only(s.tasks), :offset) && get(s.postprocessing, :ran, 0) == 1
end

@testset "Data is floating point; Float16 doesn't overflow where the result doesn't" begin
    @test_throws TypeError DomainInfo{1, Int}((:x,), (0,), (1,), (1,), nothing)
    @test_throws TypeError DomainInfo{1, Rational{Int}}((:x,), (0 // 1,), (1 // 1,), (1 // 1,), nothing)
    @test DomainInfo((:x,), (0,), (1,), (1,), nothing) isa DomainInfo{1, Float64}
    @test create_sim_data([0, 1], [2, 3], ParamDict()) isa ESimData{1, 1, 1, Float64}
    @test create_sim_data([0 // 1, 1 // 1], [1 // 3, 1 // 6], ParamDict()).u[1][1] == 1 / 3
    @test create_sim_data([SVector(0), SVector(1)], [SVector(2), SVector(2)], ParamDict()) isa LSimData{1, 1, 1, Float64}
    for T in (Float16, Float32, Float64)
        d = create_sim_data(T[-40000, 0, 40000], T[0.25, 0.25, 0.25], ParamDict())
        calculate_all_stats!(d; save = false)
        @test d.domain.spacing[1] == T(40000) && d.stats[:mass][1] == T(30000) && d.stats[:mass] isa SVector{1, T}
        d = create_sim_data(T[0, 1], T[300, 300], ParamDict())
        calculate_all_stats!(d; save = false)
        @test d.stats[:l2norm][1] ≈ T(sqrt(2) * 300) rtol = 1e-3
    end
    e = create_sim_data(Float16[-40000, 0, 40000], fill(Float16(1), 3, 3), Float16[0, 30000, 60000], ParamDict())
    r = resample_eulerian(e, (5, 3))
    @test r.domain.spacing[1] == Float16(20000) && e.domain.spacing[2] == Float16(30000)
    @test PDEStudioCore._grid_spacing((Float16[-40000, 0, 40000],), Float16)[1] == Float16(40000)
    x16 = [SVector(Float16(-40000)), SVector(Float16(40000))]   # (static particles)
    p16 = create_sim_data(x16, [SVector(Float16(0.25)), SVector(Float16(0.25))], ParamDict())
    @test p16.domain.spacing[1] == Float16(40000)
    lag = create_sim_data([x16], [[SVector(Float16(1)), SVector(Float16(1))]], Float16[0], ParamDict())
    @test isfinite(convert_to_eulerian(lag, (3, 1)).domain.spacing[1])
end

@testset "Store: the parameter cache is bounded" begin
    cache = PDEStudioCore._STORED_IDENTITY
    for n in 1:4
        st_fresh()
        q = st_params(string(n) * repeat("x", 4096))
        st_save(q, n)
        get_file_name(q)
        delete_sim_data(q)
    end
    @test length(cache) <= PDEStudioCore._STORED_MAX
    foreach(i -> (cache["/nonexistent/$i"] = ((UInt(0), 0, 0.0), nothing)), 1:PDEStudioCore._STORED_MAX)
    st_fresh()
    st_save(st_params("after"), 1)
    get_file_name(st_params("after"))
    @test length(cache) < 10
end

# Fixes of the independent review of 0.9.0 (2026-11-24; report in the PR), one case per finding
module StTags
using PDEStudioCore
@param_struct struct Limiter{K} end
@param_struct struct Wall
    id::Int
end
end
st_flat(p) = create_sim_data(collect(range(0, 1, length = 5)), fill(Float64(p[:k]), 5), p)
st_double(data) = (data.u = map(v -> 2 .* v, data.u); true)   # (changes the solution)
st_large(p) = create_sim_data(collect(range(0.0, 1.0, length = p[:n])), collect(1.0:p[:n]), p)
st_poke(data) = (data.u[1] = SVector(101.0); true)              # (changes one entry of 50 000)
st_own_error(data) = (add_stat!(data, :l1error, 7.0, :time); true)   # (a post-processor's own error statistic)

@testset "Review fixes (0.9.0)" begin
    @testset "1. the stored form doesn't depend on what the session loaded with `using`" begin
        SV = PDEStudioCore.StaticArrays.SVector
        p = Dict(:sources_at => [SV(0.25, 0.5), SV(0.75, 0.5)])
        @test get_clean_params(p)[:sources_at] == [SV(0.25, 0.5), SV(0.75, 0.5)]   # (read back as values, not text)
        code = "using PDEStudioCore; SV = PDEStudioCore.StaticArrays.SVector; " *
               "print(calculate_hash(Dict(:sources_at => [SV(0.25, 0.5), SV(0.75, 0.5)])))"
        @test read(`$(Base.julia_cmd()) --project=$(Base.active_project()) -e $code`, String) == calculate_hash(p)
        @test val2str([StTags.Wall(1)]) == "Wall[Wall(id=1)]"   # (no `Main.StTags.` prefix)
        @test PDEStudioCore._type_text(Base.OneTo{Int}) == "OneTo{Int64}"
    end

    @testset "2. values stored alike are refused instead of merged; functions are refused" begin
        @test_throws r"is a function" get_clean_params(Dict(:ic => sin))
        @test_throws r":ics\[2\] is a function" calculate_hash(Dict(:ics => ["a", cos]))
        @test val2str(StTags.Limiter{:minmod}()) == "Limiter{:minmod}" && val2str(StTags.Limiter{:superbee}()) == "Limiter{:superbee}"
        @test calculate_hash(Dict(:l => StTags.Limiter{:minmod}())) != calculate_hash(Dict(:l => StTags.Limiter{:superbee}()))
        cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1, :x => 0.1);
                               varied = create_varied_dict(:x => Any[0.1f0, 0.1]))   # (Float32 is stored as Float64)
        @test_throws r"stored alike" generate_tasks(cfg)
    end

    @testset "3. a changed reference file is handled by on_changed_sources" begin
        st_fresh()
        src = joinpath(mktempdir(), "model.jl")
        write(src, "st_src_solver(p) = create_sim_data([0.0, 1.0], [1.0, 1.0], p)\nst_src_reference(p) = _ -> 2.0\n")
        cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_src_solver); reference = :st_src_reference, sources = [src])
        run(; kw...) = run_all_simulations(cfg; calculate_stats = true, kw...)
        @test run().stats == Dict(:ran => 1) && run().stats == Dict(:cached => 1)
        open(io -> println(io, "# a comment"), src, "a")
        s = @test_logs (:warn, r"another version of the reference") match_mode = :any run()
        @test s.stats == Dict(:outdated => 1)
        @test run(on_changed_sources = :ignore).stats == Dict(:cached => 1)
        @test run(on_changed_sources = :recompute).stats == Dict(:ran => 1) && run().stats == Dict(:cached => 1)
    end

    @testset "4. a save that keeps the stored data says so" begin
        st_fresh()
        p = st_params("kept")
        st_save(p, 1)
        @test_logs (:info, r"Not saved: data of these parameters is stored already") save_sim_data(st_data(p, 2))
        @test st_stored(get_file_name(p)) == ("kept", 1.0)
        PDEStudioCore.JLD2.jldopen(f -> delete!(f, "raw"), get_file_name(p), "a+")   # (and isn't replaced without `overwrite`)
        save_sim_data(st_data(p, 3); verbose = false)
        @test !does_sim_data_exist(p)
        save_sim_data(st_data(p, 3); overwrite = true, verbose = false)
        @test st_stored(get_file_name(p)) == ("kept", 3.0)
    end

    @testset "5. a statistic without a method fails instead of counting as evaluated" begin
        st_fresh()
        old = PDEStudioCore.get_stat_registry()
        try
            register_stat!(:st_umax, :time)
            cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_solver, :k => 3); reference = :st_double_reference)
            s = run_all_simulations(cfg; calculate_stats = true)
            @test get(s.stats, :failed, 0) == 1 && occursin("has no `calc_stat", last(only(s.stats_failed)))
            @eval PDEStudioCore.calc_stat(::Val{:st_umax}, fixed, u, ana, domain) = maximum(u)
            s = run_all_simulations(cfg; calculate_stats = true)
            @test get(s.stats, :ran, 0) == 1 && haskey(load_sim_data(s.tasks[1]).stats, :st_umax)
        finally
            set_stat_registry!(old)
        end
    end

    @testset "6. methods named like references are reported" begin
        empty!(PDEStudioCore._WARNED_REFERENCE_NAMES)
        cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_solver, :k => 1),
                               Dict(:baseline => Dict(:k => 1), :weno => Dict(:k => 5)))
        @test_logs (:info, r"Method :baseline isn't run") match_mode = :any generate_tasks(cfg)
        @test length(generate_tasks(cfg)) == 1
    end

    @testset "7. relative_mass is relative" begin
        T = Float64
        domain = DomainInfo((:x,), (0.0,), (1.0,), (0.01,), nothing)
        u = [SVector(1e-10 * (1 + sin(2π * x))) for x in 0:0.01:0.99]
        @test calc_stat(Val(:relative_mass), (), u, u, domain)[1] ≈ 1.0   # (a small field keeps it)
        w = [SVector(sin(2π * x)) for x in 0:0.01:0.99]                  # (a reference whose mass cancels)
        @test isnan(calc_stat(Val(:relative_mass), (), w, w, domain)[1])
    end

    @testset "8. a post-processor that changes the solution fails (review of #46: also one entry of a large field)" begin
        st_fresh()
        cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1); postprocess = :st_double)
        s = run_all_simulations(cfg; calculate_stats = true)
        @test get(s.postprocessing, :failed, 0) == 1 && occursin("changed the solution", last(only(s.postprocessing_failed)))
        d = load_sim_data(generate_tasks(cfg)[1])
        @test d.u[1][1] == 1.0 && d.stats[:mass][1] ≈ 1.25 && !haskey(d.metadata, :postprocessed)   # (stored as it was)
        st_fresh()
        cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_large, :n => 50_000); postprocess = :st_poke)
        s = run_all_simulations(cfg; calculate_stats = true)
        @test get(s.postprocessing, :failed, 0) == 1 && load_sim_data(generate_tasks(cfg)[1]).u[1][1] == 1.0
        # a post-processor can't add a registered statistic: names are unique across the layers
        st_fresh()
        cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 2); postprocess = :st_own_error)
        s = run_all_simulations(cfg; calculate_stats = true)
        @test get(s.postprocessing, :failed, 0) == 1 && occursin("is registered", last(only(s.postprocessing_failed)))
        @test !haskey(load_sim_data(generate_tasks(cfg)[1]).stats, :l1error)
    end

    @testset "review of #46: quoted symbols in type parameters are data" begin
        l, r = Val{Symbol("left.mode")}(), Val{Symbol("right.mode")}()
        @test val2str(l) != val2str(r) && calculate_hash(Dict(:mode => l)) != calculate_hash(Dict(:mode => r))
        @test PDEStudioCore._type_text(Val{(Symbol("a.b"), :c)}) == "Val{(Symbol(\"a.b\"), :c)}"
    end

    @testset "the statistics of a file belong to one reference (reviews of #46 and #48)" begin
        st_fresh()
        src = joinpath(mktempdir(), "model.jl")
        model(c) = "st_src2_solver(p) = create_sim_data([0.0, 1.0], [1.0, 1.0], p)\nst_src2_reference(p) = _ -> $c\n"
        write(src, model(2.0))   # (reference A)
        cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_src2_solver); reference = :st_src2_reference, sources = [src])
        stats() = load_sim_data(generate_tasks(cfg)[1]).stats
        old = PDEStudioCore.get_stat_registry()
        try
            set_stat_registry!(Dict(:l1error => :time))
            run_all_simulations(cfg; calculate_stats = true)
            @test stats()[:l1error][1] == 2.0
            write(src, model(4.0))   # (reference B, same name: the code changed)
            @test run_all_simulations(cfg; calculate_stats = true).stats == Dict(:outdated => 1) && stats()[:l1error][1] == 2.0
            register_stat!(:l2error, :time)   # (a statistic is missing: all of them are evaluated with B, not a mix)
            s = @test_logs (:warn, r"evaluated\s+again with the current reference"s) match_mode = :any run_all_simulations(cfg; calculate_stats = true)
            @test s.stats == Dict(:refreshed => 1) && stats()[:l1error][1] == 6.0 && stats()[:l2error][1] ≈ sqrt(18)
            @test run_all_simulations(cfg; calculate_stats = true).stats == Dict(:cached => 1)
            write(src, model(2.0))   # (back to A: kept as outdated with :warn, evaluated again with :recompute)
            @test run_all_simulations(cfg; calculate_stats = true).stats == Dict(:outdated => 1)
            @test run_all_simulations(cfg; calculate_stats = true, on_changed_sources = :recompute).stats == Dict(:ran => 1)
            @test stats()[:l1error][1] == 2.0 && stats()[:l2error][1] ≈ sqrt(2)
        finally
            set_stat_registry!(old)
        end
    end

    @testset "review of #48: Unicode module names; Float32 scatter of large values" begin
        @eval module ΔStTags; export UnicodeTag; struct UnicodeTag{K} end; end
        p = Dict(:t => Val{ΔStTags.UnicodeTag{1}}())
        before = (val2str(p[:t]), calculate_hash(p))
        @eval using .ΔStTags: UnicodeTag
        @test before == (val2str(p[:t]), calculate_hash(p)) && before[1] == "Val{UnicodeTag{1}}()"
        lag = create_sim_data([[SVector(0.0f0), SVector(1.0f0)]], [[SVector(1.0f30), SVector(1.0f30)]], Float32[0], ParamDict())
        e = convert_to_eulerian(lag, (2, 1))
        @test all(v -> v[1] == 1.0f30, e.u) && eltype(eltype(e.u)) === Float32
    end

    @testset "contract: prefix loads skip links; complex data is refused" begin
        if Sys.isunix()
            dir = st_fresh()
            p = st_params("linked")
            path = st_save(p, 1)
            external = joinpath(mktempdir(), "external.jld2")
            mv(path, external); symlink(external, path)
            @test_throws SimFileNotFoundError load_sim_data(basename(path)[1:12])
        end
        @test_throws r"values of type ComplexF64" create_sim_data([0.0, 1.0], [1.0 + 2im, 2.0 + 0im], ParamDict())
        @test_throws r"values of type ComplexF64" create_sim_data([SVector(0.0)], [SVector(1.0 + 1im)], ParamDict())
        st_fresh()
    end
end

# The identity of parameter values (docs/src/data.md, "What identifies a parameter value"), pinned: the stored text and
# the hash of representative values, the same in this session (`using StaticArrays`) and in a fresh one without it.
# A failure here means normalisation changed: that is a new hash format, never a silent fix (CLAUDE.md).
const ST_CORPUS_PRELUDE = """
module StCorpus
using PDEStudioCore
abstract type AbstractBC end
@param_struct struct Wall <: AbstractBC; id::Int; end
@param_struct struct Limiter{K} end
struct Matrix end
struct Domain{GEO, FI, FT}   # (like a geometric domain: a label, data, functions and a derived field)
    label::GEO
    mins::Float64
    is_interior::FI
    get_tag::FT
    bc_map::Dict{Int, AbstractBC}
    volume::Float64
end
PDEStudioCore.param_identity(d::Domain) = (; label = d.label, mins = d.mins, bc_map = d.bc_map)
end
"""
const ST_CORPUS = [
    "50" => ("50", "b9f27849763fc3ee7361a06036ef329530f6b56e214c92ae61ef690d623f17fa"),
    "0.5" => ("0.5", "00ac8ba79233969e7ec276996b097ba8d96f2bdd1229580f6dfb3395a9c9ac67"),
    "0.5f0" => ("0.5", "00ac8ba79233969e7ec276996b097ba8d96f2bdd1229580f6dfb3395a9c9ac67"),
    "true" => ("true", "aa28ecfec4d33e8df0a1203198a50a45ccd4bc14af77c807736ddca061fbf395"),
    "\"upwind\"" => ("upwind", "4bd5f3c038828a93295ec5796abd280d113a509463d053459cc3bf7e2ab45f47"),
    ":sym" => (":sym", "3aac14729a53c26a719ec60c870b61361c4024bdce4535e50843c65340675f5d"),
    "'c'" => ("'c'", "895f17656ea9c815e192f49c20e7fe86d00cc9d865972f452d40b8c5324eef7a"),
    "nothing" => ("Nothing", "46b305f58f6c4e0e95564e7a68e7a115b8fb965be6475eed1bacfc41e58f50a0"),
    "(20, 15)" => ("(20, 15)", "514bb70e74cfc1790bdfc5b8d8a4fbfea0b256f466f2326c02d1be3a0fea1a5f"),
    "[0.1, 0.2]" => ("Float64[0.1, 0.2]", "a469708b22fbe28af0995e9988b83d84a563c316bf10431652d38fe1b6f97455"),
    "[1 2; 3 4]" => ("reshape(Int64[1, 3, 2, 4], (2, 2))", "9e38e6675c59d49d7271e7830a126b0cfdea61e8748d2a78707fc60481945611"),
    "PDEStudioCore.StaticArrays.SVector(1.0, 2.0)" => ("Float64[1.0, 2.0]", "4970cec9cb50d3bedb13ad4b9c01a93cd14ae4630b866d7d4bd5212ad40b370b"),
    "[PDEStudioCore.StaticArrays.SVector(0.25, 0.5), PDEStudioCore.StaticArrays.SVector(0.75, 0.5)]" => ("SVector{2, Float64}[Float64[0.25, 0.5], Float64[0.75, 0.5]]", "c46f274a56f9d84325b330d1a51349e2392a06dffdb6434f8c27f982787316ee"),
    "Dict(:a => 1, :b => \"x\")" => ("Dict{Symbol, Any}(:a => 1, :b => \"x\")", "df28499082a3d61b918c878545138425ee225b74d6796b1c8fa17d4ced12da7d"),
    "Float64" => ("Float64", "f9c477815d8c5b0c733c098aa8c84b35423f1382671902bd08ac5aebeb76f972"),
    "Val{:minmod}()" => ("Val{:minmod}()", "a83f2bdd193eb65af4370a744a468a44e864779dc801751e4f49875aa103351b"),
    "1:10" => ("Int64[1, 2, 3, 4, 5, 6, 7, 8, 9, 10]", "43fdb8ffb0eac9f04793a0c39697ec51f0a5d93c1877cb81727971776efa2ab5"),
    "Dict{Int, StCorpus.AbstractBC}(1 => StCorpus.Wall(1))" => ("Dict{Int64, AbstractBC}(1 => Wall(id=1))", "7f5923ac9fec95d39561f7292b1e5e61fb5cacdf56880d8f5f63b68e2f5d28e8"),
    "StCorpus.Limiter{:minmod}()" => ("Limiter{:minmod}", "5f8d994bff177ebc041f3bc2be8d9f128d7165ed959ae9732586c0213f0cd5e1"),
    "Val{Symbol(\"left.mode\")}()" => ("Val{Symbol(\"left.mode\")}()", "6d289c2679807b60f7764204f4243edf6bb33726f5067334e51a42443b0c5b97"),
    "Val{StCorpus.Matrix}()" => ("Val{Matrix}()", "918036f99fdc9ab0713acef15a59c6562a7e38c502a83ada7e44dec542f53b95"),
    "StCorpus.Domain(Val(:box), 0.0, x -> true, x -> 0, Dict{Int, StCorpus.AbstractBC}(1 => StCorpus.Wall(1)), 1.0)" => ("Domain(label=Val{:box}(), mins=0.0, bc_map=Dict{Int64, AbstractBC}(1 => Wall(id=1)))", "22188af0891847795bf1cb2e2d1855126237a6e387c24d5f47f062905bd72d58")
]

@testset "Parameter identity: the pinned corpus" begin
    include_string(Main, ST_CORPUS_PRELUDE)
    for (code, (text, hash)) in ST_CORPUS
        v = include_string(Main, code)
        @test val2str(get_clean_params(Dict(:v => v))[:v]) == text
        @test calculate_hash(Dict(:v => v)) == hash
    end
    script = "using PDEStudioCore; include_string(Main, $(repr(ST_CORPUS_PRELUDE))); " *
             "for c in $(repr(first.(ST_CORPUS))); println(calculate_hash(Dict(:v => include_string(Main, c)))); end"
    fresh = split(read(`$(Base.julia_cmd()) --project=$(Base.active_project()) -e $script`, String))
    @test fresh == [last(last(e)) for e in ST_CORPUS]   # (no `using StaticArrays`, no `using .StCorpus` there)
    # types by name only: `Base.Matrix` and a `Matrix` of one's own are one value; a configuration with both is refused
    @test calculate_hash(Dict(:v => Val{Base.Matrix}())) == calculate_hash(Dict(:v => Val{StCorpus.Matrix}()))
    cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1, :tag => Val{Base.Matrix}());
                           varied = create_varied_dict(:tag => Any[Val{Base.Matrix}(), Val{StCorpus.Matrix}()]))
    @test_throws r"stored alike" generate_tasks(cfg)
    # a domain is identified by what its `param_identity` names (label, bounds, conditions): not by its functions or its
    # derived volume
    bcs = Dict{Int, StCorpus.AbstractBC}(1 => StCorpus.Wall(1))
    box(label, f, vol = 1.0) = StCorpus.Domain(Val(label), 0.0, f, x -> 0, bcs, vol)
    @test calculate_hash(Dict(:domain => box(:box, x -> true))) == calculate_hash(Dict(:domain => box(:box, x -> x[1] < 0.5, 0.5)))
    @test calculate_hash(Dict(:domain => box(:box, x -> true))) != calculate_hash(Dict(:domain => box(:half, x -> x[1] < 0.5)))
    # strict: functions and values of types without a declared identity are refused, also nested
    @test_throws r":v is a function" calculate_hash(Dict(:v => sin))
    @test_throws r":v\[1\] has the type Matrix, which doesn't declare" calculate_hash(Dict(:v => [StCorpus.Matrix()]))
    @test_throws r"must return a NamedTuple" (@eval PDEStudioCore.param_identity(::StCorpus.Matrix) = 1; calculate_hash(Dict(:v => StCorpus.Matrix())))
end

@testset "Review fixes (#50)" begin
    @testset "a re-evaluation drops statistics that are no longer registered" begin
        st_fresh()
        src = joinpath(mktempdir(), "model.jl")
        model(c) = "st_src3_solver(p) = create_sim_data([0.0, 1.0], [1.0, 1.0], p)\nst_src3_reference(p) = _ -> $c\n"
        write(src, model(2.0))   # (reference A)
        cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_src3_solver); reference = :st_src3_reference, sources = [src])
        stats() = load_sim_data(generate_tasks(cfg)[1]).stats
        old = PDEStudioCore.get_stat_registry()
        try
            set_stat_registry!(Dict(:l1error => :time))
            run_all_simulations(cfg; calculate_stats = true)
            write(src, model(4.0))   # (reference B)
            set_stat_registry!(Dict(:l2error => :time))   # (L1 unregistered, L2 registered: missing, so all are evaluated again)
            s = @test_logs (:warn, r"would be evaluated\s+again"s) match_mode = :any run_all_simulations(cfg; calculate_stats = true, dry_run = true)
            @test s.stats == Dict(:refreshed => 1) && stats()[:l1error][1] == 2.0   # (a dry run changes nothing)
            @test run_all_simulations(cfg; calculate_stats = true).stats == Dict(:refreshed => 1)
            @test !haskey(stats(), :l1error) && stats()[:l2error][1] ≈ sqrt(18)   # (the L1 of A is gone)
            register_stat!(:l1error, :time)
            @test run_all_simulations(cfg; calculate_stats = true).stats == Dict(:ran => 1) && stats()[:l1error][1] == 6.0
        finally
            set_stat_registry!(old)
        end
    end

    @testset "module names follow Julia's identifier syntax" begin
        @eval module ∇; export GradientTag; struct GradientTag end; end
        p = Dict(:t => Val{∇.GradientTag}())
        before = (val2str(p[:t]), calculate_hash(p))
        @eval using .∇: GradientTag
        @test before == (val2str(p[:t]), calculate_hash(p)) && before[1] == "Val{GradientTag}()"
    end
end

# Fixes of the review of #52 (reviews/2026-11-24-pull52-identity-codex.md)
module StId
using PDEStudioCore
struct Forged; mode::Int; end
PDEStudioCore.param_identity(x::Forged) = x.mode == 1 ? (; left = 1, right = 2) : NamedTuple{(Symbol("left=1, right"),)}((2,))
struct Hidden; public_value::Int; hidden_value::Int; end
Base.propertynames(::Hidden) = (:public_value,)
@param_struct Hidden
struct Key; id::Int; work::Int; end
PDEStudioCore.param_identity(k::Key) = (; id = k.id)
struct FromSources; a::Int; end   # (its identity is declared in a source file of the configuration)
end
st_sources_solver(p) = create_sim_data([0.0, 1.0], [3.0, 3.0], p)
st_run_from_function(cfg) = run_all_simulations(cfg)   # (the pipeline started from a function: an older world)

@testset "Review fixes (#52)" begin
    # identity field names are plain identifiers: another name could forge another identity's text
    @test val2str(StId.Forged(1)) == "Forged(left=1, right=2)"
    @test_throws r"isn't a plain Julia identifier" calculate_hash(Dict(:v => StId.Forged(2)))
    # `@param_struct` takes every stored field, also one the property interface hides
    @test calculate_hash(Dict(:v => StId.Hidden(1, 1))) != calculate_hash(Dict(:v => StId.Hidden(1, 2)))
    # Dict keys are of one plain type (Symbol, integer, String; review of #56): declared values, containers or mixed
    # types as keys are refused, so nothing a key's identity leaves out, and no two keys of one text, can order them
    @test_throws r"keys of type .*Key" calculate_hash(Dict(:v => Dict(StId.Key(1, 9) => "low", StId.Key(2, 0) => "high")))
    @test_throws r"keys of type Vector" calculate_hash(Dict(:v => Dict([StId.Key(1, 9)] => "low")))
    @test_throws r"keys of type Any" calculate_hash(Dict(:v => Dict{Any, Int}("label_2" => 1, :label_2 => 2)))
    @test_throws r"keys of type Float64" calculate_hash(Dict(:v => Dict(0.5 => 1)))
    for d in (Dict(:b => 1, :a => 2), Dict("b" => 1, "a" => 2), Dict(10 => 1, 2 => 2))
        r = Dict(reverse(collect(d)))   # (the same mapping, inserted the other way round)
        @test calculate_hash(Dict(:v => d)) == calculate_hash(Dict(:v => r))
    end
    # a declaration in a source file of the configuration counts, also when the pipeline is started from a function
    st_fresh()
    src = joinpath(mktempdir(), "identity.jl")
    write(src, "PDEStudioCore.param_identity(x::StId.FromSources) = (; a = x.a)\n")
    cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_sources_solver, :v => StId.FromSources(1)); sources = [src])
    @test length(st_run_from_function(cfg).ran) == 1
    # a filter value is a parameter value: a function is refused (it would match the text "Closure")
    save_sim_data(create_sim_data([0.0], [1.0], ParamDict(:value => "Closure")); verbose = false)
    @test_throws r"is a function" delete_sim_data(ParamDict(:value => sin); dry_run = true)
end

# Fixes of the review of #54 (reviews/2026-11-24-pull54-identity-codex.md)
module StId54
using PDEStudioCore
struct Nested; m::Int; end
PDEStudioCore.param_identity(x::Nested) = (; detail = (; left = 1, right = 2))
@param_struct struct LabelMap; labels::Dict{String, Int}; end
end

@testset "Review fixes (#54)" begin
    # named tuples aren't parameter values: a declared identity is one already (top level and inside an identity)
    @test_throws r":v is a named tuple" calculate_hash(Dict(:v => (left = 1, right = 2)))
    @test_throws r":v.detail is a named tuple" calculate_hash(Dict(:v => StId54.Nested(1)))
    # dictionary keys keep the order of hash format 4 (`string`), also inside a declared identity: "phase\tA" (a tab)
    # before "phase0", though its stored text "phase\\tA" sorts after it
    m = StId54.LabelMap(Dict("phase\tA" => 1, "phase0" => 2))
    @test val2str(m) == "LabelMap(labels=Dict{String, Int64}(\"phase\\tA\" => 1, \"phase0\" => 2))"
    # a one-pass filter is read once
    st_fresh()
    src = joinpath(mktempdir(), "run.jld2")
    mv(st_save(st_params("skip"), 1), src)
    st_fresh()
    @test isempty(import_sim_data(src; filter_pairs = Iterators.Stateful([:k => "keep"])))
end

# Fixes of the review of #58 (reviews/2026-11-24-pull58-identity-codex.md)
struct StTaggedIndex <: Integer   # (a user-defined Integer: two distinct keys print alike)
    i::Int
    side::Symbol
end
Base.show(io::IO, x::StTaggedIndex) = print(io, x.i)
Base.isequal(a::StTaggedIndex, b::StTaggedIndex) = a.i == b.i && a.side === b.side
Base.:(==)(a::StTaggedIndex, b::StTaggedIndex) = isequal(a, b)
Base.hash(k::StTaggedIndex, h::UInt) = hash(k.i, h)

@testset "Review fixes (#58)" begin
    # Dict keys of explicit types only: Symbol, String, Int64 (since the full review of 0.9.0: no other integer widths)
    @test_throws r"keys of type StTaggedIndex" calculate_hash(Dict(:v => Dict(StTaggedIndex(1, :left) => 10, StTaggedIndex(1, :right) => 20)))
    @test_throws r"keys of type Int32" calculate_hash(Dict(:v => Dict(Int32(1) => 1)))
    @test calculate_hash(Dict(:v => Dict(3 => 1))) isa String
    # a stored file whose parameters this version doesn't accept (e.g. written by an earlier one) is foreign: listings,
    # deletions, tidy and imports go on with the other files
    dir = st_fresh()
    good = st_save(st_params("good"), 1)
    bad = joinpath(dir, "9"^64 * ".jld2")
    cp(good, bad)
    PDEStudioCore.JLD2.jldopen(f -> (delete!(f, "params"); f["params"] = ParamDict(:k => "bad", :m => Dict(0.5 => 1))), bad, "a+")
    @test find_sim_data(; verbose = false) == [good] && size(sim_data_table(), 1) == 1
    @test delete_sim_data(Dict(:k => "good"); dry_run = true) == [good]
    @test tidy_sim_data().foreign == [bad]
    src = mktempdir()
    cp(good, joinpath(src, "good.jld2")); cp(bad, joinpath(src, "bad.jld2"))
    st_fresh()
    imported = @test_logs (:warn, r"aren't valid parameters of this version") match_mode = :any import_sim_data(src)
    @test length(imported) == 1 && st_stored(get_file_name(st_params("good"))) == ("good", 1.0)
end

# Fixes of the whole-codebase review of 0.9.0 (reviews/2026-11-25-full-codebase-codex.md) and the review of #60
struct StCoding <: Integer   # (a user-defined integer with a declared identity: both values print as 2)
    value::Int
    variant::Symbol
end
Base.show(io::IO, x::StCoding) = print(io, x.value)
PDEStudioCore.param_identity(x::StCoding) = (; value = x.value, variant = x.variant)
st_fallback_reference(p) = _ -> 3.0
PDEStudioCore.calc_stat(::Val{:st_fallback}, fixed, u, ana, domain) =   # (the solution without a reference, else the reference)
    all(a -> all(isnan, a), ana) ? first(u) : first(ana)

@testset "Review fixes (0.9.0, full review)" begin
    # numbers are Int64, Float64 (Float32/Float16 stored as Float64) or Bool: no other widths, BigInt, own types
    for v in (UInt64(1), Int128(1), big(1), Int32(1), 1 // 2, 1 + 2im, StCoding(2, :a))
        @test_throws r"numbers in parameters are Int64" calculate_hash(Dict(:v => v))
    end
    @test_throws r":v\[1\] has the type Int32" calculate_hash(Dict(:v => Int32[1, 2]))
    @test_throws r"is a set" calculate_hash(Dict(:v => Set(["label", :label])))
    @test calculate_hash(Dict(:v => [1, 2], :b => true, :x => 1.5)) isa String
    # a sweep over raw values that are stored alike is refused, also Float32 against Float64
    cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1, :x => 1.5);
                           varied = create_varied_dict(:x => Any[1.5f0, 1.5]))
    @test_throws r"stored alike" generate_tasks(cfg)
    # a source file listed twice is refused (the sources are a set)
    src = joinpath(mktempdir(), "model.jl")
    write(src, "st_twice_solver(p) = create_sim_data([0.0, 1.0], [1.0, 1.0], p)\n")
    twice = SimulationConfig(create_param_dict(:sim_func_name => :st_twice_solver); sources = [src, src])
    @test_throws r"more than once" run_all_simulations(twice)
    # the sources are included in their order: the configuration's own file, the last entry, may override a helper
    st_fresh()
    dir = mktempdir()
    helper, own = joinpath(dir, "helper.jl"), joinpath(dir, "config.jl")
    write(helper, "st_last_value() = 1.0\nst_last_solver(p) = create_sim_data([0.0, 1.0], fill(st_last_value(), 2), p)\n")
    write(own, "st_last_value() = 2.0\n")
    last_cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_last_solver); sources = [helper, own])
    @test length(run_all_simulations(last_cfg).ran) == 1
    @test [u[1] for u in load_sim_data(only(generate_tasks(last_cfg))).u] == [2.0, 2.0]

    old = PDEStudioCore.get_stat_registry()
    try
        # a metadata-only save keeps the record of what the statistics pass evaluated, with the statistics
        st_fresh()
        model(c) = "st_meta_solver(p) = create_sim_data([0.0, 1.0], [1.0, 1.0], p)\nst_meta_reference(p) = _ -> $c\n"
        write(src, model(2.0))
        mcfg = SimulationConfig(create_param_dict(:sim_func_name => :st_meta_solver); reference = :st_meta_reference, sources = [src])
        set_stat_registry!(Dict(:l1error => :time))
        run_all_simulations(mcfg; calculate_stats = true)
        d = load_sim_data(generate_tasks(mcfg)[1])
        d.metadata[:note] = "edited"
        save_sim_data(d; overwrite = true, verbose = false)
        @test load_sim_data(generate_tasks(mcfg)[1]).metadata[:stat_records][:reference][:evaluated] == [:l1error]
        write(src, model(4.0))
        set_stat_registry!(Dict(:l2error => :time))
        run_all_simulations(mcfg; calculate_stats = true)
        register_stat!(:l1error, :time)
        run_all_simulations(mcfg; calculate_stats = true)
        @test load_sim_data(generate_tasks(mcfg)[1]).stats[:l1error][1] == 6.0   # (against B, not A's 2)

        # a statistic that uses the reference isn't evaluated without one (no fallback value), and is with one
        st_fresh()
        set_stat_registry!(Dict(:st_fallback => :time))
        fcfg(ref) = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1); reference = ref)
        run_all_simulations(fcfg(nothing); calculate_stats = true)
        @test !haskey(load_sim_data(generate_tasks(fcfg(nothing))[1]).stats, :st_fallback)
        @test run_all_simulations(fcfg(:st_fallback_reference); calculate_stats = true).stats == Dict(:ran => 1)
        @test load_sim_data(generate_tasks(fcfg(nothing))[1]).stats[:st_fallback][1] == 3.0
    finally
        set_stat_registry!(old)
    end
end

struct StChar <: AbstractChar   # (a character type of its own: two variants print alike)
    c::Char
    variant::Symbol
end
Base.codepoint(c::StChar) = codepoint(c.c)
struct StText <: AbstractString   # (a string type that declares an identity it wouldn't be stored by)
    s::String
    variant::Symbol
end
PDEStudioCore.param_identity(x::StText) = (; s = x.s, variant = x.variant)
struct StTag{X} end
@param_struct StTag
@enum StColor st_red st_blue
st_aux_solver(p) = create_sim_data([0.0, 1.0], [1.0, 1.0], p)
PDEStudioCore.calc_stat(::Val{:st_aux}, fixed, u, domain) = first(u)   # (of the data alone)

@testset "Review fixes (#63)" begin
    hash_of(v) = calculate_hash(Dict(:v => v))
    # characters are `Char`s; a string or enum type of one's own that declares an identity is refused
    @test_throws r"characters in parameters are `Char`s" hash_of(StChar('a', :left))
    @test_throws r":v\[1\] is a character" hash_of([StChar('a', :left)])
    @test_throws r"declares `param_identity` but is a string" hash_of(StText("a", :left))
    @test hash_of('a') isa String && hash_of(SubString("abc", 1, 2)) == hash_of("ab") && hash_of(st_red) != hash_of(st_blue)
    # a type is written as text: the values among its parameters are ones that print as themselves
    for v in (Val{Int32(1)}(), Val{0x01}(), Vector{Val{Int32(1)}}, [Val{Int32(1)}()], StTag{Int32(1)}(), Val{(1, Int32(2))}(),
              Dict{Symbol, Val{UInt8(1)}}(:a => Val{UInt8(1)}()))
        @test_throws r"type parameter" hash_of(v)
    end
    # (`Tuple{Vararg{Int64}}` and `Vector{<:Real}` don't read back and are refused, see "types the store can't read
    # back" below; types of one's own with a `Vararg` or a bound are stored by their name)
    for v in (Val{1}(), Val{:a}(), Val{(1, 'b')}(), StTag{:a}(), Int32, Tuple{Vararg{StTag}}, Vector{<:StTag}, Val{nothing}(),
              PDEStudioCore.StaticArrays.SVector{2, Float64}, [PDEStudioCore.StaticArrays.SVector(1.0, 2.0)])
        @test hash_of(v) isa String
    end
    @test hash_of(Val{1}()) != hash_of(Val{1.0}()) && hash_of(StTag{:a}()) != hash_of(StTag{:b}())

    dir = mktempdir()
    # the configuration's own file is recorded on its own: a helper that becomes the configuration file is changed code
    st_fresh()
    a, b = joinpath(dir, "a.jl"), joinpath(dir, "b.jl")
    write(a, "st_role_solver(p) = create_sim_data([0.0, 1.0], [10.0, 10.0], p)\n")
    write(b, "st_role_solver(p) = create_sim_data([0.0, 1.0], [20.0, 20.0], p)\n")
    role(files) = SimulationConfig(create_param_dict(:sim_func_name => :st_role_solver); sources = files)
    run_all_simulations(role([a, b]))
    task = only(generate_tasks(role([a, b])))
    @test load_sim_data(task).u[1][1] == 20.0 && load_sim_data(task).metadata[:configuration_source] == bytes2hex(open(PDEStudioCore.sha256, b))
    r = run_all_simulations(role([b, a]); on_changed_sources = :recompute)
    @test length(r.changed) == 1 && load_sim_data(task).u[1][1] == 10.0
    @test isempty(run_all_simulations(role([b, a])).changed)
    # a file listed under two paths (a symbolic link and its file) is listed twice
    if Sys.isunix()
        alias = joinpath(dir, "alias.jl")
        symlink(a, alias)
        @test_throws r"more than once" run_all_simulations(role([alias, a]))
    end

    old = PDEStudioCore.get_stat_registry()
    try
        # a statistic deleted from the data and saved is due again
        st_fresh()
        set_stat_registry!(Dict(:st_aux => Symbol[]))
        acfg = SimulationConfig(create_param_dict(:sim_func_name => :st_aux_solver))
        run_all_simulations(acfg; calculate_stats = true)
        p = only(generate_tasks(acfg))
        d = load_sim_data(p)
        delete!(d.stats, :st_aux)
        d.metadata[:note] = "reviewed"
        save_sim_data(d; overwrite = true, verbose = false)
        @test run_all_simulations(acfg; calculate_stats = true).stats == Dict(:ran => 1) && haskey(load_sim_data(p).stats, :st_aux)
        d = load_sim_data(p)   # (a metadata edit keeps the record)
        d.metadata[:note] = "again"
        save_sim_data(d; overwrite = true, verbose = false)
        @test run_all_simulations(acfg; calculate_stats = true).stats == Dict(:cached => 1)

        # a run without a reference leaves the reference layer as it is (a statistic that uses the reference isn't
        # evaluated without one); back with A, the new one is evaluated against A
        st_fresh()
        set_stat_registry!(Dict(:st_aux => Symbol[]))
        fcfg(ref) = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1); reference = ref)
        run_all_simulations(fcfg(:st_fallback_reference); calculate_stats = true)
        register_stat!(:st_fallback, :time)
        run_all_simulations(fcfg(nothing); calculate_stats = true)
        q = only(generate_tasks(fcfg(nothing)))
        @test !haskey(load_sim_data(q).stats, :st_fallback)
        @test run_all_simulations(fcfg(:st_fallback_reference); calculate_stats = true).stats == Dict(:ran => 1)
        @test load_sim_data(q).stats[:st_fallback][1] == 3.0
        @test run_all_simulations(fcfg(:st_fallback_reference); calculate_stats = true).stats == Dict(:cached => 1)
    finally
        set_stat_registry!(old)
    end
end

st_meta_named_solver(p) = create_sim_data([0.0, 1.0], [2.0, 2.0], p; metadata = Dict(:configuration_source => "calibration record 47"))
st_ref_a(p) = _ -> 2.0
st_ref_b(p) = _ -> 4.0

@testset "Review fixes (497a7ab)" begin
    hash_of(v) = calculate_hash(Dict(:v => v))
    # `nothing`/`missing` are values on their own only: nested, they'd be stored as the types, which are values too
    @test hash_of(nothing) != hash_of(Nothing) && hash_of(missing) != hash_of(Missing)
    for v in (Any[nothing], [1.0, missing], (nothing,), Dict(1 => nothing), :a => missing, StTag{:a}() => nothing)
        @test_throws r"inside a container or an identity" hash_of(v)
    end
    @test hash_of(Any[Nothing]) isa String && hash_of(Union{Nothing, Float64}[1.0]) isa String
    # NaN as a type parameter (NaNs with other bits are other types, all written `NaN`)
    nan2 = reinterpret(Float64, reinterpret(UInt64, NaN) | 1)
    for v in (Val{NaN}(), Val{nan2}(), Val{NaN32}(), StTag{(1, NaN)}())
        @test_throws r"NaN as a type parameter" hash_of(v)
    end
    @test hash_of(Val{Inf}()) isa String

    dir = mktempdir()
    # a stored `:configuration_source` that isn't one of the stored source digests isn't the pipeline's record
    st_fresh()
    own = joinpath(dir, "config.jl")
    write(own, "# configuration\n")
    mcfg = SimulationConfig(create_param_dict(:sim_func_name => :st_meta_named_solver); sources = [own])
    run_all_simulations(mcfg)
    p = only(generate_tasks(mcfg))
    path = get_file_name(p)
    PDEStudioCore._update_metadata!(path, :configuration_source => "calibration record 47")   # (as an earlier solver wrote it)
    r = run_all_simulations(mcfg; on_changed_sources = :recompute)
    @test isempty(r.changed) && length(r.cached) == 1 && load_sim_data(p).metadata[:configuration_source] == "calibration record 47"
    # a file listed under two paths, a hard link and its file, is listed twice
    if Sys.isunix()
        twin = joinpath(dir, "twin.jl")
        run(`ln $own $twin`)
        @test_throws r"more than once" run_all_simulations(SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1);
                                                                            sources = [own, twin]))
    end

    old = PDEStudioCore.get_stat_registry()
    try
        # a statistic that isn't registered any more, but is still stored, stays in the record of what was evaluated:
        # a re-evaluation with another reference drops it, so registered again it is evaluated against that one
        st_fresh()
        q = create_param_dict(:sim_func_name => :st_aux_solver)
        c = SimulationConfig(q; reference = :st_ref_a)
        set_stat_registry!(Dict(:l1error => :time))
        run_all_simulations(c; calculate_stats = true)
        set_stat_registry!(Dict(:l2error => :time))
        run_all_simulations(c; calculate_stats = true)
        @test load_sim_data(q).metadata[:stat_records][:reference][:evaluated] == [:l1error, :l2error]
        c.reference = :st_ref_b
        run_all_simulations(c; calculate_stats = true)
        @test !haskey(load_sim_data(q).stats, :l1error)
        register_stat!(:l1error, :time)
        @test run_all_simulations(c; calculate_stats = true).stats == Dict(:ran => 1)
        @test load_sim_data(q).stats[:l1error][1] == 6.0   # (against B: |1 - 4| twice)
    finally
        set_stat_registry!(old)
    end
end

const ST_PP_RUNS = Ref(0)
st_pp_count(d) = (ST_PP_RUNS[] += 1; add_stat!(d, :pp_mark, 1.0, Symbol[]); true)
st_pp_wipe(d) = (empty!(d.metadata); d.metadata[:note] = "mine"; true)   # (also takes the pipeline's entries out)
st_solver_mass(p) = (d = st_aux_solver(p); add_stat!(d, :mass, 123.0, :time); d)   # (a solver statistic of a registered name)
const ST_REF_FILE = Ref("")
st_editing_solver(p) = (write(ST_REF_FILE[], "st_timed_ref(p) = _ -> 4.0\n"); st_aux_solver(p))   # (the file edited during the run)
st_val(p, k) = (d = load_sim_data(p); haskey(d.stats, k) ? d.stats[k][1][1] : missing)

@testset "Self-review (0.9.0)" begin
    JLD2 = PDEStudioCore.JLD2
    record(p, k) = JLD2.jldopen(f -> haskey(f, k) ? f[k] : missing, get_file_name(p), "r")
    old = PDEStudioCore.get_stat_registry()
    try
        # statistics computed without being saved aren't recorded as evaluated by a later call that saves nothing
        st_fresh()
        set_stat_registry!(Dict(:mass => :time))
        p = create_param_dict(:sim_func_name => :st_aux_solver)
        run_all_simulations(SimulationConfig(p))
        d = load_sim_data(p)
        calculate_all_stats!(d; save = false)
        calculate_all_stats!(d)
        @test !haskey(PDEStudioCore.JLD2.jldopen(PDEStudioCore._file_metadata, get_file_name(p), "r"), :stat_records)
        @test run_all_simulations(SimulationConfig(p); calculate_stats = true).stats == Dict(:ran => 1) && st_val(p, :mass) == 2.0

        # an object loaded before a later pass, saved again: its records travel with its statistics (A's values with
        # A's record), so the next pass with B evaluates them again
        st_fresh()
        set_stat_registry!(Dict(:l1error => :time))
        c = SimulationConfig(p; reference = :st_ref_a)
        run_all_simulations(c; calculate_stats = true)
        early = load_sim_data(p)
        c.reference = :st_ref_b
        run_all_simulations(c; calculate_stats = true)
        early.metadata[:note] = "edited"
        save_sim_data(early; overwrite = true, verbose = false)
        @test occursin("st_ref_a", load_sim_data(p).metadata[:stat_records][:reference][:record]) && st_val(p, :l1error) == 2.0
        @test run_all_simulations(c; calculate_stats = true).stats == Dict(:ran => 1) && st_val(p, :l1error) == 6.0
        same = load_sim_data(p)   # (the same values: the record is kept)
        same.metadata[:note] = "again"
        save_sim_data(same; overwrite = true, verbose = false)
        @test run_all_simulations(c; calculate_stats = true).stats == Dict(:cached => 1)

        # the post-processors run again when the reference layer changes (another reference), not for a pass without
        # a reference
        st_fresh()
        ST_PP_RUNS[] = 0
        set_stat_registry!(Dict(:l1error => :time, :l2error => :time))
        pc(ref) = SimulationConfig(p; reference = ref, postprocess = :st_pp_count)
        run_all_simulations(pc(:st_ref_a); calculate_stats = true)
        set_stat_registry!(Dict(:l2error => :time))
        run_all_simulations(pc(:st_ref_b); calculate_stats = true)   # (drops the unregistered L1)
        run_all_simulations(pc(nothing); calculate_stats = true, force_stats = true)   # (L2 without a reference: dropped)
        @test ST_PP_RUNS[] == 2 && st_val(p, :pp_mark) == 1.0

        # the pipeline's metadata entries are reserved: a post-processor can't take them out
        st_fresh()
        dir = mktempdir()
        helper = joinpath(dir, "helper.jl")
        write(helper, "st_helper_value() = 1.0\n")
        wc = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1); sources = [helper], postprocess = :st_pp_wipe)
        run_all_simulations(wc)
        md = load_sim_data(only(generate_tasks(wc))).metadata
        @test md[:note] == "mine" && haskey(md, :sources) && haskey(md, :configuration_source) && haskey(md, :provenance)
        write(helper, "st_helper_value() = 2.0\n")
        @test length(run_all_simulations(wc; on_changed_sources = :recompute).changed) == 1

        # a solver can't attach a registered statistic (names are unique across the layers)
        st_fresh()
        set_stat_registry!(Dict(:l1error => :time, :mass => :time))
        q = create_param_dict(:sim_func_name => :st_solver_mass)
        s = run_all_simulations(SimulationConfig(q; reference = :st_ref_a); calculate_stats = true)
        @test length(s.failed) == 1 && occursin("is registered", last(only(s.failed)))

        # the reference is recorded as it was included: a file edited while the solvers run is a changed reference
        st_fresh()
        ST_REF_FILE[] = joinpath(dir, "ref.jl")
        write(ST_REF_FILE[], "st_timed_ref(p) = _ -> 2.0\n")
        tc = SimulationConfig(create_param_dict(:sim_func_name => :st_editing_solver); reference = :st_timed_ref, sources = [ST_REF_FILE[]])
        run_all_simulations(tc; calculate_stats = true)
        tp = only(generate_tasks(tc))
        @test st_val(tp, :l1error) == 2.0
        @test run_all_simulations(tc; calculate_stats = true).stats == Dict(:outdated => 1)   # (was :cached with 2.0)
        run_all_simulations(tc; calculate_stats = true, force_stats = true)
        @test st_val(tp, :l1error) == 6.0
    finally
        set_stat_registry!(old)
    end
end

@testset "Store: the import summary tells a duplicate source from a run stored already" begin
    st_fresh()
    a = st_save(create_param_dict(:k => 1, :extra => 1), 7)
    b = st_save(create_param_dict(:k => 1, :extra => 2), 7)
    src = mktempdir()
    foreach(f -> cp(f, joinpath(src, basename(f))), (a, b))
    st_fresh()
    logs, imported = Test.collect_test_logs() do
        import_sim_data(src; remove_keys = [:extra])
    end
    @test length(imported) == 1
    summary = only(filter(l -> startswith(l.message, "Imported"), logs)).message
    @test occursin("1 duplicate source", summary) && !occursin("stored already", summary)
    logs, imported = Test.collect_test_logs() do   # (the run is stored now: both sources are stored already)
        import_sim_data(src; remove_keys = [:extra])
    end
    summary = only(filter(l -> startswith(l.message, "Imported"), logs)).message
    @test isempty(imported) && occursin("2 skipped (stored already)", summary) && !occursin("duplicate", summary)
end

@testset "Parameters: containers and types the store can't read back are refused" begin
    st_fresh()
    hash_of(v) = calculate_hash(Dict(:v => v))
    clean(v) = get_clean_params(Dict(:v => v))[:v]
    # (they were stored as the String of their text, and hashed as that text)
    @test_throws r":v has elements of type SubString\{String\}.*String\.\(split" hash_of(split("He,Ar", ","))
    @test_throws r":v has elements of type UnitRange\{Int64\}.*collect\." hash_of([1:2, 3:5])
    @test_throws r":v has elements of type Tuple\{Float64, Vararg\{Float64\}\}.*Any\[" hash_of([(1.0,), (1.0, 2.0)])
    @test_throws r":v is a Dict with values of type SubString\{String\}" hash_of(Dict(:a => SubString("xy", 1, 1)))
    @test_throws r":v\[2\] has elements of type SubString" hash_of(Any[1, split("a,b", ",")])
    @test_throws r":v\[:a\]\[1\] has elements of type UnitRange" hash_of(Dict(:a => ([1:2, 3:4],)))
    # types as values, and in `Val{…}`: only types the reader reads (no `where` clauses or `<:` bounds)
    for T in (Vector{T} where T <: Real, Vector{<:Real}, SubString{String}, Tuple{Vararg{Float64}}, Val{UnitRange{Int64}})
        @test_throws r":v is the type .*, which the store can't read back" hash_of(T)
    end
    @test_throws r":v has the type Val\{SubString\{String\}\}, which the store can't read back" hash_of(Val{SubString{String}}())
    @test_throws r":v\[1\] is the type" hash_of(Any[Vector{<:Real}])
    # at every place values are checked: a sweep, a filter, the parameters of a configuration
    cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1, :species => ["He"]);
                           varied = create_varied_dict(:species => [split("He,Ar", ","), ["He"]]))
    @test_throws r":species has elements of type SubString" generate_tasks(cfg)
    st_save(st_params(1), 1)   # (a filter is checked against the stored runs)
    @test_throws r":species has elements of type SubString" find_sim_data(Dict(:species => split("He", ",")); verbose = false)
    @test_throws r":species has elements" run_all_simulations(SimulationConfig(
        create_param_dict(:sim_func_name => :st_flat, :k => 1, :species => split("He", ","))))
    # the neighbouring values stay: plain text elements, a range on its own (the Vector of its elements), untyped
    # vectors of tuples of different lengths, Dicts of plain values, and types the reader reads
    @test hash_of(String.(split("He,Ar", ","))) == hash_of(["He", "Ar"]) && clean(String.(split("He,Ar", ","))) == ["He", "Ar"]
    @test hash_of(1:3) == hash_of([1, 2, 3]) && hash_of(collect.([1:2, 3:5])) == hash_of([[1, 2], [3, 4, 5]])
    @test clean(Any[(1.0,), (1.0, 2.0)]) == Any[(1.0,), (1.0, 2.0)] && clean(Any[SubString("ab", 1, 1)]) == Any["a"]
    @test clean(Dict(:a => "x", :b => 1:2)) == Dict{Symbol, Any}(:a => "x", :b => [1, 2])
    @test clean(Vector{Real}) === Vector{Real} && clean(Val{Tuple{Int64, Symbol}}()) === Val{Tuple{Int64, Symbol}}()
    # types of one's own are stored by their name, as their values are (unchanged)
    @test clean(StColor) == "StColor" && clean(Dict{Int, StColor}()) == "Dict{Int64, StColor}()" && clean([st_red]) isa String
    # (`is_param_object` tells whether a literal reads back, as documented: these don't)
    @test is_param_object(split("He,Ar", ",")) && is_param_object([1:2, 3:5]) && !is_param_object(Any[(1.0,), (1.0, 2.0)])
end

@testset "Parameters: pairs are refused" begin
    st_fresh()
    hash_of(v) = calculate_hash(Dict(:bc => v))
    # (they were stored as the String `Pair(first=…, second=…)`, which doesn't read back)
    @test_throws r":bc is a Pair.*a tuple `\(a, b\)` or a Dict" hash_of(:inflow => 1.5)
    @test_throws r":bc\[1\] is a Pair" hash_of([:left => :wall, :right => :open])
    @test_throws r":bc\[1\] is a Pair" hash_of((:a => 1, 2))
    @test_throws r":bc\[:a\] is a Pair" hash_of(Dict(:a => (:b => 1)))
    cfg = SimulationConfig(create_param_dict(:sim_func_name => :st_flat, :k => 1, :bc => (:inflow, 1.5));
                           varied = create_varied_dict(:bc => [(:inflow, 1.5), :inflow => 2.0]))
    @test_throws r":bc is a Pair" generate_tasks(cfg)
    st_save(st_params(1), 1)
    @test_throws r":bc is a Pair" find_sim_data(Dict(:bc => :inflow => 1.5); verbose = false)
    # the ways to write them instead; a Pair is still a literal of a file of values
    @test get_clean_params(Dict(:bc => (:inflow, 1.5)))[:bc] === (:inflow, 1.5)
    @test get_clean_params(Dict(:bc => Dict(:inflow => 1.5)))[:bc] == Dict(:inflow => 1.5)
    @test str2val(param_literal(:inflow => 1.5)) === (:inflow => 1.5) && !is_param_object(:inflow => 1.5)
    # the rule: an accepted value that is no text and holds nothing of one's own (stored as text by design) reads back as
    # data, never as the String of its text (a compact corpus; the values that read back keep their hashes, pinned above)
    own(v) = occursin(r"StColor|st_red", repr(v))   # (an enum and its type: stored as text by design)
    blocks = Any[1, 1.5, 0.1f0, true, "a", SubString("ab", 1, 1), :s, 'c', Int64, Val{:x}(), Vector{Real}, st_red, 1:2,
                 split("a,b", ","), [1:2], [(1.0,), (1.0, 2.0)], :a => 1, Vector{<:Real}, StColor, SVector(1.0, 2.0)]
    corpus = Any[(x,) for x in blocks]   # (tuples of two: each type compiles, a minute in all)
    for x in blocks, y in blocks
        append!(corpus, (Any[x, y], [x, y], Dict(:k => x, :l => y)))
    end
    accepted, text = 0, Any[]
    for v in corpus
        c = try
            get_clean_params(Dict(:v => v))[:v]
        catch e
            e isa ArgumentError || rethrow()
            continue
        end
        accepted += 1
        c isa String && !own(v) && push!(text, v)
    end
    @test isempty(text)
    @test 500 < accepted < length(corpus)
end
