@enum TestColor TestColor_red TestColor_blue

@testset "Serialization primitives (val2str & str2val)" begin
    # Base primitives & edge cases
    @test val2str("") == "<empty>"
    @test str2val("<empty>") == "" && str2val("") == ""
    @test val2str(42) == "42" && str2val("42") === 42
    @test val2str(3.14) == "3.14" && str2val("3.14") === 3.14
    @test val2str(:sample_sym) == ":sample_sym" && str2val(":sample_sym") === :sample_sym
    @test val2str(Float64) == "Float64" && str2val("Float64") === Float64
    @test val2str(missing) == "Missing"
    # Enum values are distinguishable (they have no fields, so they are written by name)
    @test val2str(TestColor_red) == "TestColor.TestColor_red" && str2val("TestColor.TestColor_red") == "TestColor.TestColor_red"
    @test calculate_hash(Dict(:c => TestColor_red)) != calculate_hash(Dict(:c => TestColor_blue))
    @test calculate_hash(Dict(:c => TestColor_red)) == calculate_hash(get_clean_params(Dict(:c => TestColor_red)))

    # Strings: unquoted at top level, quoted inside containers
    @test val2str("plain_str"; top_level = true) == "plain_str"
    @test val2str("nested_str"; top_level = false) == "\"nested_str\""
    @test str2val("\"nested_str\"") == "nested_str"

    # Containers
    @test str2val(val2str([1, 2, 3])) == [1, 2, 3]
    @test str2val(val2str((10, "nested", :val))) == (10, "nested", :val)
    @test val2str((5,)) == "(5,)" && str2val(val2str((5,))) == (5,)
    parsed_d = str2val(val2str(Dict(:a => 1, :b => [10, 20])))
    @test parsed_d isa Dict && parsed_d[:a] == 1 && parsed_d[:b] == [10, 20]
    @test str2val("Dict{Symbol, Int64}()") == Dict{Symbol, Int64}()
    @test isequal(str2val("Float64[1.0, NaN]"), [1.0, NaN])
    @test str2val("Val{:x}()") === Val(:x)
    @test str2val("Symbol(\"a b\")") === Symbol("a b")
    @test val2str('a') == "'a'" && str2val(val2str('a')) === 'a'
    @test str2val(val2str(['a', 'b'])) == ['a', 'b']
    # Multidimensional arrays keep their shape (vectors are written as before)
    @test val2str([1 2; 3 4]) == "reshape(Int64[1, 3, 2, 4], (2, 2))"
    @test str2val(val2str([1 2; 3 4])) == [1 2; 3 4]
    @test str2val(val2str(zeros(2, 1, 3))) == zeros(2, 1, 3)
    # Integers beyond Int64/UInt64 are parsed as numbers, not strings
    @test str2val(val2str(big(2)^100)) == big(2)^100
    @test str2val(val2str(typemax(Int128))) === typemax(Int128)

    # Numeric expressions typed into a UI
    @test str2val("2π") ≈ 2π
    @test str2val("-Inf") == -Inf
    @test str2val("1/4") == 0.25
    @test str2val("1:3") == 1:3
    @test str2val("nothing") === nothing

    # Closures & fallbacks
    @test val2str(x -> x + 1) == "Closure"
    @test str2val("raw_unparsed_string") == "raw_unparsed_string"
    @test str2val("sin") == "sin"  # function names stay strings

    # Arbitrary code is never executed
    @test str2val("exit()") == "exit()"
    @test str2val("rm(\"x\")") == "rm(\"x\")"
    @test str2val("run(`echo hacked`)") isa String
    # ... and literals neither reach live global state nor request unbounded computations
    @test str2val("EnvDict()") isa String
    @test str2val("Dict(:a => 1)") == Dict(:a => 1)
    @test str2val("BigInt(3)^(10^7)") isa String
    @test str2val("(BigInt(10)^10000)^10000") isa String      # nested powers
    @test str2val("(BigInt(3)//1)^(10^7)") isa String         # other exact types
    @test str2val("(BigInt(3) + 0im)^(10^6)") isa String
    @test str2val("1:10^9") isa String                         # hashing would write out every element
    @test str2val("(BigInt(3)//1)^(2^62)") isa String          # the bound itself must not overflow
    @test str2val("(" * join(fill("1:900000", 20), ", ") * ")") isa String   # the limit is for the whole value
    @test @elapsed(str2val("reshape(1:2^48, (2^24, 2^24))")) < 1               # lazy arrays aren't walked
    @test @allocated(str2val("Vector{Float16}[0:2^26]")) < 2^20                # ... nor collected by typed containers
    @test str2val("Vector{Float64}[" * join(fill("1:10^6", 50), ", ") * "]") isa String   # (any number of them)
    @test str2val("[1:3, 4:6]") isa String && str2val("1:3") == 1:3            # ranges only on their own
    @test str2val("NTuple{2^62, Int}") isa String                              # crashed the compiler
    @test str2val("Array{Int, 2}") == Matrix{Int} && str2val("Val{2^62}()") == Val{2^62}()
    @test str2val("reshape([1, 2], (-1, -2))") isa String && str2val("reshape([1, 2], (1, 2))") == [1 2]
    @test str2val("reshape(1:0, (2^32, 2^32))") isa String                     # wrapped dimensions
    @test str2val("(1:9223372036854775807, 1:9223372036854775807)") isa String # no Int overflow in the count
    @test str2val("[1, 2, 3]") == [1, 2, 3] && str2val("Dict(:a => (1, 2))") == Dict(:a => (1, 2))
    @test str2val("BigInt(2)^100") == big(2)^100 && str2val("2^10") == 1024 && str2val("1:10") == 1:10
end

@testset "Parameter normalisation & hashing" begin
    p = create_param_dict(:f => "sin", :c => "pi", :n => "1", :x => 0.1, :tup => (1, 2), :v => [1, 2],
                          :s => :sym, :h => 0.5f0, :e => "", :nothing_val => nothing)
    clean = get_clean_params(p)
    # Strings are never re-interpreted (they used to turn into functions/numbers and break lookups)
    @test clean[:f] == "sin" && clean[:c] == "pi" && clean[:n] == "1" && clean[:e] == ""
    # Float32 parameters print without the `f0` suffix and are stored as Float64 (as before);
    # `nothing` stays `nothing` instead of becoming the type `Nothing`.
    @test clean[:tup] == (1, 2) && clean[:v] == [1, 2] && clean[:s] === :sym && clean[:h] === 0.5
    @test clean[:nothing_val] === nothing
    @test calculate_hash(clean) == calculate_hash(p)
    @test calculate_hash(get_clean_params(clean)) == calculate_hash(p)

    # Different values never share a hash (Chars used to become the type `Char`, matrices lost their shape)
    @test get_clean_params(create_param_dict(:c => 'a'))[:c] === 'a'
    @test calculate_hash(create_param_dict(:c => 'a')) != calculate_hash(create_param_dict(:c => 'b'))
    @test get_clean_params(create_param_dict(:m => [1 2; 3 4]))[:m] == [1 2; 3 4]
    @test calculate_hash(create_param_dict(:m => [1 2; 3 4])) != calculate_hash(create_param_dict(:m => [1, 3, 2, 4]))

    # The hash format is stable (regression values of hash format 4, PDEStudioCore 0.8), so stored data is found again
    # across sessions
    @test calculate_hash(create_param_dict(:N => 50, :cfl => 0.5, :scheme => "upwind")) ==
          "3c92391b93e06f73fdaef02e7882ae09c3524454c0ac20ed1ba6d1d528390a98"
    @test calculate_hash(create_param_dict(:Ns => (20, 15), :sim_func_name => :advection_solver_1d,
                                           :tag => "", :values => [0.1, 0.2])) ==
          "c58c578bfe5535b8f407a14468a1d8932919fb7ae8d5ca814a1f9976f65c3c3f"
    @test calculate_hash(create_param_dict(:N => 50, :cfl => 0.5)) == "122a1fb4e9b0a6ae99f3639c865def41dade5a32475aceb019b4b73828b7c9de"
    @test PDEStudioCore._identity(get_clean_params(create_param_dict(:N => 50, :s => "a"))) ==
          "PDEStudioCore hash format 4\nd17:Dict{Symbol, Any}2:y1:N#5:Int642:50y1:ss1:a"
    # values that `isequal` (or a printed text) takes for one another have distinct encodings
    for (a, b) in ((1, 1.0), (true, 1), (1, "1"), ([1 2], [1, 2]), ([1, 2], (1, 2)), (Int[], Float64[]),
                   (Dict(1 => 2), Dict(1 => 2.0)), (:a, "a"), (nothing, "nothing"), (0.0, -0.0))
        @test calculate_hash(Dict(:k => a)) != calculate_hash(Dict(:k => b))
    end
    # (pairs are no parameter values; their encoding still differs from a tuple's)
    @test !PDEStudioCore._same_value("a" => 1, ("a", 1))
end

@testset "Hash text: ambiguous top-level strings are quoted" begin
    @test val2str("upwind") == "upwind" && val2str("a b") == "a b" && val2str("") == "<empty>"
    for s in ("x, b => 1", "1, cfl => 0.5, N => 3", "<empty>")
        @test val2str(s) == repr(s)
        @test str2val(val2str(s)) == s
        @test get_clean_params(Dict(:a => s))[:a] == s
    end
    # text that cannot be mistaken for pairs stays unquoted (the stored parameters keep their hashes)
    for s in ("a => b", "say \"hi\"", " lead", "Cuboid((1, 2), (3, 4))", "Dict(1 => A, 2 => B)", "x, y")
        @test val2str(s) == s
    end
    @test calculate_hash(Dict(:a => "x, b => 1")) != calculate_hash(Dict(:a => "x", :b => 1))
    @test calculate_hash(Dict(:a => "<empty>")) != calculate_hash(Dict(:a => ""))
    @test val2str(["x, y"]) == "String[\"x, y\"]"   # inside containers strings were always quoted
    @test val2str(["", "x"]) == "String[\"\", \"x\"]" && str2val(val2str(["", "x"])) == ["", "x"]
    @test val2str(("", 1)) == "(\"\", 1)" && str2val(val2str(("", 1))) == ("", 1)
end

@testset "Integer powers in str2val" begin
    @test str2val("2^10") === 1024 && str2val("2^62") === 2^62
    @test str2val("10^-6") === 1.0e-6 && str2val("2^-1") === 0.5      # like Julia's literal `2^-1`
    @test str2val("10^19") isa String && str2val("2^63") isa String   # would wrap around: refused
    @test str2val("(-2)^63") === typemin(Int)
    @test str2val("Int8(2)^7") isa String && str2val("UInt8(2)^7") === UInt8(128)
    @test str2val("BigInt(2)^100") == big(2)^100 && str2val("2.0^-3") === 0.125
    @test str2val("1:10^6") == 1:10^6
end
