cff_line(p) = create_sim_data(collect(range(0.0, 1.0, length = 5)), fill(1.0, 5), p)

# name => checksum of every file in the data folder, to show that nothing was written
cff_snapshot() = Dict(f => bytes2hex(open(PDEStudioCore.sha256, joinpath(get_save_path(), "data", f)))
                      for f in readdir(joinpath(get_save_path(), "data")))
cff_hash(path) = first(splitext(basename(path)))

@testset "config_from_files" begin
    old_path = get_save_path()
    try
        @testset "a sweep of an example: one method per file, the tasks are the files" begin
            set_save_path!(mktempdir())
            ex = test_advection_1d()
            ex.shared[:N] = 20
            s = run_all_simulations(ex)
            files = String[f for f in s.files if f !== nothing]
            @test length(files) == 12   # (3 methods × 4 cfl; :exact is a reference)
            before = cff_snapshot()
            cfg = config_from_files(files)
            @test cfg isa SimulationConfig
            @test cfg.defaults == [Symbol("run_", i) for i in 1:12]   # (in the order of the files)
            @test Set(keys(cfg.shared)) == Set([:N, :c, :T, :sim_func_name])
            @test all(m -> Set(keys(m)) == Set([:scheme, :cfl]), values(cfg.methods))
            @test isempty(cfg.varied) && cfg.reference === nothing && cfg.postprocess === nothing && isempty(cfg.sources)
            tasks = generate_tasks(cfg)
            @test calculate_hash.(tasks) == cff_hash.(files)
            dry = run_all_simulations(cfg; dry_run = true)
            @test isempty(dry.ran) && length(dry.cached) == 12 && Set(dry.files) == Set(files)
            labelled = config_from_files(files; labels = ["m$i" for i in 1:12])
            @test labelled.defaults == [Symbol("m", i) for i in 1:12]
            @test calculate_hash.(generate_tasks(labelled)) == cff_hash.(files)
            @test cff_snapshot() == before   # (nothing written)
        end

        @testset "one file; equality as the hash sees it; a key some files lack" begin
            set_save_path!(mktempdir())
            p1 = Dict(:sim_func_name => :cff_line, :flag => true, :k => 1, :x => 1.0, :only => "a")
            p2 = Dict(:sim_func_name => :cff_line, :flag => 1, :k => 1, :x => 1)
            for p in (p1, p2)
                save_sim_data(cff_line(p); verbose = false)
            end
            f1, f2 = get_file_name(p1), get_file_name(p2)
            before = cff_snapshot()
            one = config_from_files(f1)
            @test isempty(one.methods) && isempty(one.defaults)
            @test one.shared == get_clean_params(p1)
            @test calculate_hash.(generate_tasks(one)) == [cff_hash(f1)]
            named = config_from_files([f1]; labels = [:solo])
            @test named.defaults == [:solo] && isempty(named.methods[:solo])
            @test calculate_hash.(generate_tasks(named)) == [cff_hash(f1)]
            cfg = config_from_files([f1, f2]; labels = ["with_bool", :with_int])
            @test Set(keys(cfg.shared)) == Set([:sim_func_name, :k])   # (`true` isn't `1`, `1.0` isn't `1`)
            @test cfg.methods[:with_bool][:flag] === true && cfg.methods[:with_int][:flag] === 1
            @test cfg.methods[:with_bool][:x] === 1.0 && cfg.methods[:with_int][:x] === 1
            @test cfg.methods[:with_bool][:only] == "a" && !haskey(cfg.methods[:with_int], :only)
            @test calculate_hash.(generate_tasks(cfg)) == cff_hash.([f1, f2])
            @test cff_snapshot() == before
        end

        @testset "refused: what isn't a run of the store, bad labels" begin
            set_save_path!(mktempdir())
            data = joinpath(get_save_path(), "data")
            pa = Dict(:sim_func_name => :cff_line, :k => 1)
            pb = Dict(:sim_func_name => :cff_line, :k => 2)
            save_sim_data(cff_line(pa); verbose = false)
            save_sim_data(cff_line(pb); verbose = false)
            fa, fb = get_file_name(pa), get_file_name(pb)
            msg(f) = try f(); "" catch e; e isa ArgumentError ? e.msg : rethrow() end

            @test_throws ArgumentError config_from_files(String[])
            @test occursin("doesn't exist", msg(() -> config_from_files(joinpath(data, "nope.jld2"))))
            @test occursin("folder", msg(() -> config_from_files(data)))
            # (a copy under another name, and one under a hash name that isn't its parameters')
            other = joinpath(data, "copy.jld2"); cp(fa, other)
            @test occursin("named like a run", msg(() -> config_from_files([other])))
            wrong = joinpath(data, repeat("ab", 32) * ".jld2"); cp(fa, wrong)
            @test occursin("another hash than its name", msg(() -> config_from_files([fa, wrong])))
            rm(other); rm(wrong)
            # (outside the store: another store's data folder, and a loose file)
            elsewhere = mktempdir()
            mkpath(joinpath(elsewhere, "data")); cp(fa, joinpath(elsewhere, "data", basename(fa)))
            m = msg(() -> config_from_files([joinpath(elsewhere, "data", basename(fa))]))
            @test occursin("isn't in the data folder", m) && occursin("set_save_path!", m) && occursin("import_sim_data", m)
            cp(fa, joinpath(elsewhere, basename(fa)))
            m = msg(() -> config_from_files(joinpath(elsewhere, basename(fa))))
            @test occursin("import_sim_data", m) && !occursin("set_save_path!", m)
            if Sys.isunix()
                link = joinpath(data, repeat("cd", 32) * ".jld2"); symlink(fa, link)
                @test occursin("symbolic link", msg(() -> config_from_files([link])))
                rm(link)
            end
            # (the same run twice, also by another path)
            @test occursin("same run", msg(() -> config_from_files([fa, fb, joinpath(data, ".", basename(fa))])))
            # (labels)
            @test occursin("2 labels for 1", msg(() -> config_from_files([fa]; labels = ["a", "b"])))
            @test occursin("given twice", msg(() -> config_from_files([fa, fb]; labels = ["a", :a])))
            @test occursin("reference method", msg(() -> config_from_files([fa, fb]; labels = ["a", "exact"])))
            @test occursin("reserved", msg(() -> config_from_files([fa, fb]; labels = ["a", "Shared"])))
            @test occursin("empty", msg(() -> config_from_files([fa, fb]; labels = ["a", ""])))
            @test_throws ArgumentError config_from_files([fa, fb]; labels = ["a", 2])
            # (a file of another format)
            pc = Dict(:sim_func_name => :cff_line, :k => 3)
            save_sim_data(cff_line(pc); verbose = false)
            fc = get_file_name(pc)
            PDEStudioCore._set_key!(fc, "format_version", 3)
            @test occursin("another format", msg(() -> config_from_files([fa, fc])))
            # (a stored parameter `:ignore` can't be a method parameter: it would be read as the keys to leave out)
            pi1 = Dict(:sim_func_name => :cff_line, :k => 1, :ignore => [:k])
            pi2 = Dict(:sim_func_name => :cff_line, :k => 1, :ignore => [:sim_func_name])
            save_sim_data(cff_line(pi1); verbose = false); save_sim_data(cff_line(pi2); verbose = false)
            @test occursin(":ignore", msg(() -> config_from_files([get_file_name(pi1), get_file_name(pi2)])))
            @test calculate_hash.(generate_tasks(config_from_files(get_file_name(pi1)))) == [cff_hash(get_file_name(pi1))]
        end

        @testset "a store of another process: private solver, @param_struct values" begin
            store = mktempdir()
            writer = """
                using PDEStudioCore, StaticArrays
                PDEStudioCore.@param_struct struct CffWall; kind::Symbol; alpha::Float64; end
                function cff_private_solver(params)
                    K = params[:K]; x = collect(range(-1.0, 1.0, length = K))
                    leak = params[:wall].kind === :ghost ? 3e-4 : 0.0
                    return create_sim_data(x, [1.0 + 0.1 * xi - leak for xi in x], params)
                end
                set_target_module!(Main); set_save_path!(ARGS[1])
                shared = Dict{Symbol, Any}(:sim_func_name => :cff_private_solver, :K => 12, :T => 1.0)
                methods = Dict{Symbol, Any}(:cons => Dict(:wall => CffWall(:cons, 1.0)),
                                            :ghost => Dict(:wall => CffWall(:ghost, 1.0)),
                                            :gas => Dict(:wall => CffWall(:gas, 0.5), :K => 16))
                s = run_all_simulations(SimulationConfig(shared, methods, [:cons, :ghost, :gas]))
                foreach(println, s.files)
                """
            out = read(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $writer $store`, String)
            files = String.(filter(endswith(".jld2"), split(out, '\n')))
            @test length(files) == 3
            @test !isdefined(@__MODULE__, :CffWall) && !isdefined(@__MODULE__, :cff_private_solver)
            set_save_path!(store)
            before = cff_snapshot()
            cfg = config_from_files(files; labels = ["cons", "ghost", "gas"])
            @test cfg.shared == Dict(:sim_func_name => :cff_private_solver, :T => 1.0)   # (K = 12, 12, 16: a method parameter)
            @test cfg.methods[:ghost][:wall] == "CffWall(kind=:ghost, alpha=1.0)" && cfg.methods[:gas][:K] == 16
            @test calculate_hash.(generate_tasks(cfg)) == cff_hash.(files)
            @test cff_snapshot() == before
        end
    finally
        set_save_path!(old_path)
    end
end
