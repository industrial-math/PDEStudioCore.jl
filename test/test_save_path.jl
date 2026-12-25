# The public getters and setters of the save path and the conversion-cache switch (used by PDEStudio's figure layer)
@testset "save path and conversion cache: public access" begin
    old_path = get_save_path()
    old_cache = cache_enabled()
    try
        @testset "set_save_path! creates data/ and figures/ by default" begin
            root = joinpath(mktempdir(), "store")
            @test set_save_path!(root) === true
            @test get_save_path() == root
            @test isdir(joinpath(root, "data")) && isdir(joinpath(root, "figures"))
        end

        @testset "set_save_path!(path; create = false) only points the store at the folder" begin
            parent = mktempdir()
            root = joinpath(parent, "elsewhere")
            @test set_save_path!(root; create = false) === true
            @test get_save_path() == root
            @test !ispath(root)                      # nothing created, not even the folder
            @test isempty(readdir(parent))
            @test get_save_path() == root && !ispath(root)   # the getter creates nothing either
            p = create_param_dict(:k => "sp_nothing_here")
            @test !does_sim_data_exist(p)
            @test_throws SimFileNotFoundError load_sim_data(p)
            @test !ispath(root)
            # a run written there creates data/ (and nothing else)
            save_sim_data(create_sim_data(collect(range(0.0, 1.0, length = 3)), fill(1.0, 3), p))
            @test readdir(root) == ["data"]
            @test does_sim_data_exist(p)
        end

        @testset "create = false: the path is made absolute, an existing store is read as is" begin
            store = mktempdir()
            set_save_path!(store)
            p = create_param_dict(:k => "sp_kept")
            save_sim_data(create_sim_data(collect(range(0.0, 1.0, length = 4)), fill(2.0, 4), p))
            rm(joinpath(store, "figures"))
            set_save_path!(mktempdir())
            @test !does_sim_data_exist(p)
            cd(dirname(store)) do
                @test set_save_path!(basename(store); create = false)
            end
            @test get_save_path() == store
            @test isabspath(get_save_path())
            @test does_sim_data_exist(p)
            @test all(v -> v[1] == 2.0, load_sim_data(p).u)
            @test !ispath(joinpath(store, "figures"))   # not recreated
        end

        @testset "a failed create leaves the save path unchanged" begin
            store = mktempdir()
            set_save_path!(store)
            blocker = joinpath(mktempdir(), "a_file")
            write(blocker, "x")
            @test (@test_logs (:error, r"Failed to create") set_save_path!(joinpath(blocker, "sub"))) === false
            @test get_save_path() == store
        end

        @testset "cache_enabled reads the switch of enable_cache!" begin
            enable_cache!(true)
            @test cache_enabled() === true
            enable_cache!(false)
            @test cache_enabled() === false
        end
    finally
        set_save_path!(old_path; create = false)
        enable_cache!(old_cache)
    end
end
