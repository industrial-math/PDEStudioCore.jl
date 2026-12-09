# Advanced Simulation Configurations

Beyond running a few methods, you will often want to sweep parameter spaces, compare against an exact solution, post-process every dataset, or make a batch reproducible from its source files. All of this is configured through the keyword arguments of [`SimulationConfig`](@ref).

## 1. Varied Parameters (Sweeps)

`varied` maps parameter names to vectors (or ranges) of values. The backend runs the Cartesian product of all vectors for every active method:

```julia
config = SimulationConfig(shared, methods, [:upwind];
    varied = Dict(:N => [50, 100, 200], :cfl => 0.1:0.2:0.9),
)
```

A varied key is applied to a method only if the method's parameters (shared plus overrides) contain that key. This lets you sweep a parameter that only some methods use (e.g. `:theta` of a θ-scheme) without duplicating the runs of the others. Duplicate parameter sets are removed, and a key that no active method uses triggers a warning (usually a typo).

### Tuple Sweeps

If your solver expects a tuple (e.g. a 2D resolution `:Ns => (100, 100)`), sweep its entries independently by appending `__x`, `__y`, `__z` or `__1`, `__2`, … to the base key. The tuple is reconstructed (as `Tuple{Int, Int}` for integers) before it reaches your solver:

```julia
varied = Dict(
    :Ns__x => [50, 100],   # first entry
    :Ns__y => [50, 100],   # second entry
)
```

This sweeps the entries independently (here 2 × 2 runs). To change several entries *together*, e.g. for a
convergence study on square grids, address them with one key: `__xy` (`__xz`, `__yz`, `__xyz`) sets the named
entries and `__all` every entry of the tuple to the same value. The swept values are then plain numbers, which
frontends can use directly as slider positions and axis values:

```julia
varied = Dict(:Ns__all => [50, 100, 200])   # (50, 50), (100, 100), (200, 200)
```

`__all` works for tuples of any length (the shape comes from the tuple in the parameters), so one sweep
definition serves 1D, 2D and 3D setups. The generated parameters—and therefore the data files—are identical to
those of an explicit tuple sweep such as `:Ns => [(50, 50), (100, 100), (200, 200)]`.

### Parameters that change together

Different parameters that follow each other, e.g. a grid size and an initial cell width of a few grid cells, are
one dimension of the sweep, made by [`joint_sweep`](@ref): its `i`-th run sets every parameter to its `i`-th value
(zipped instead of the Cartesian product), and the other swept parameters form the product with it:

```julia
Ns = [40, 80, 160]
varied = create_varied_dict(joint_sweep(:Grid_Ns__1 => Ns, :IC_cell => 6 ./ Ns), :PDE_epsilon => [1e-2, 1e-3])
# 3 × 2 runs: (N, cell) = (40, 0.15), (80, 0.075), (160, 0.0375) for each ε
```

The entry is a key joining the parameters with `&` (`Symbol("Grid_Ns__1&IC_cell")`, each may address tuple entries)
with tuples of their values, so it is stored like any other sweep. The runs have the parameters, and therefore the
data files, of configurations with these values set: results of an earlier configuration per grid size are found
again.

## 2. Analytical Reference Functions

Error statistics (L1/L2 errors, …) need the exact solution. Provide the **name of a reference factory**: a function that receives the run's parameters and returns the exact solution as a function of a spacetime coordinate `x::SVector{D}` (`x[end]` is the time for transient data). The factory lets the exact solution depend on the parameters (wave speed, initial condition, …):

```julia
exact_wave_factory(params) = x -> SVector(sin(2π * (x[1] - params[:c] * x[end])))

config = SimulationConfig(shared, methods, [:upwind];
    reference = :exact_wave_factory,
)
run_all_simulations(config; calculate_stats = true)
```

The factory (like the solver and the post-processor) is looked up by name in the target module ([`set_target_module!`](@ref), default `Main`): it must be defined there, imported functions aren't resolved. A function of a package is named through a wrapper in the configuration's source file, e.g. `analytical_solution(p) = HyperCloud.analytical_solution(p)`. A reference or post-processor that doesn't resolve is an error before anything runs. The reference may return an `SVector`, a tuple/vector or (for scalar fields) a plain number. It is evaluated once at every grid node or particle, in parallel. Statistics that come out entirely `NaN` (for example errors without a reference) are dropped.

Methods whose name contains a word starting with `analytic`, `reference`, `exact`, `baseline` or `true` (e.g. `:analytic`, `:exact_solution`) are treated as reference methods and skipped by the pipeline; frontends can generate them on demand with [`generate_reference_simdata`](@ref).

## 3. Custom Post-Processing

`postprocess` names a function that receives every dataset after the statistics pass, with the statistics of the simulation and reference layers (see [Statistic layers](statistics.md#Statistic-layers)): the solver's (e.g. volumes, run time) and the registered ones (e.g. errors), so it can compute from them (e.g. volume-weighted errors). Add statistics (`add_stat!`) or metadata and return `true` to save them; any other return value (including `nothing`) adds nothing (and removes what it added in an earlier run). A post-processor adds statistics of its own: one that changes the parameters, the solution or a statistic of the layers above (its values, shape or kept dimensions) fails and nothing is saved (a different result belongs into the solver; the registered statistics belong to the statistics pass), and names are unique (a registered name, or one another post-processor added, is an error). It runs without its own earlier statistics and without those of other post-processors (they stay), so it doesn't have to be idempotent. Each file records the post-processors that ran on it (per name: the digests of the `sources` and the package's version, and the statistics it added), so each runs once per state of the layers above: on new data, for a post-processor of another name (configurations that differ only in the post-processor share their data files), and again when the layers above change (a statistic evaluated, replaced or removed, also by hand, or another reference: its record holds the fingerprint of the layers it ran on). Data post-processed by another version of it (other `sources` or package version; with `on_changed_sources = :ignore` only another package version) is kept and counted as `outdated` with `on_changed_sources = :warn` (with a warning), and post-processed again with `:recompute`; `force_postprocess = true` runs it on every dataset again. The pipeline's metadata entries (`:provenance`, `:sources`, `:configuration_source`, `:stat_records`, `:postprocessed`) are reserved: what a post-processor does to them is undone. Files of earlier formats aren't post-processed (see "Data of earlier versions" on the *Data* page). Return `true` only when it added statistics or changed `metadata`: saving rewrites the file (and drops its cached conversions).

```julia
function add_maximum(data)
    add_stat!(data, :maximum, maximum(v -> v[1], data.u), Symbol[])
    return true   # save the modified dataset
end

config = SimulationConfig(shared, methods, [:upwind]; postprocess = :add_maximum)
```

## 4. Source Files

`sources` lists files that are included into the target module at the start of [`run_all_simulations`](@ref), so your solvers and reference functions are always defined and up to date (`load_sources = false` skips that, for a caller that includes them itself). For reproducibility, the SHA-256 digest of every source file is stored with each newly computed dataset (`data.metadata[:sources]`, mapping the absolute path to its digest), and the digest of the configuration's own file, the last one, on its own (`data.metadata[:configuration_source]`).

**The helper files are a set, the configuration's own file comes last.** The files are included in the order of `sources`. The helper files (solvers, references, post-processors, statistics) each define their own names and don't depend on another helper being included before them, nor redefine what another helper defines. The file that builds the configuration (the one whose last expression is the `SimulationConfig`, or a function returning it) is the last entry: it is included after the helpers, so it may use and override what they define. [`load_config_file`](@ref) puts the file it runs last (so do the loaders built on it, PDEStudio's `load_config_file!` and HyperCloud's `@sim`); list it last yourself when you write `sources` by hand. A run records the digests of its files and which one is the configuration's (a helper that becomes the configuration file counts as changed code), not the order of the helpers, so a configuration whose results depend on the order of the helpers isn't supported (it would reuse results made with the other order). A file listed twice is refused, also under two paths (a symbolic or hard link and its file). Runs stored without a record of the configuration file (0.9.0 and earlier) are compared by the digests of all files only. Shared code belongs in one helper (or a package) that the other helpers don't redefine.

The digests are compared on later runs: a stored result made with other source code (other contents of the source files, or another version of the solver's package) is kept with a warning by default. `on_changed_sources = :recompute` runs these tasks again, `:ignore` keeps them silently. Every dataset written by this version also records its provenance in its metadata (`data.metadata[:provenance]`: versions, host, git commit, solver and wall time, see [Metadata](data.md#Metadata)).

```julia
config = SimulationConfig(shared, methods, [:upwind];
    sources = ["src/wave_equations.jl", "src/boundary_conditions.jl", @__FILE__],   # the helpers, then this file
)
```

### Configuration files

A configuration file is a Julia file whose last value is the `SimulationConfig`, or a function without arguments that returns it:

```julia
# configs/advection.jl
include("solvers.jl")                    # relative to this file

get_config() = SimulationConfig(shared, methods, [:upwind]; sources = [joinpath(@__DIR__, "references.jl")])
```

[`load_config_file`](@ref) runs such a file in the target module and returns its configuration, with the file as the last source. Anything else the file ends with is an error ([`to_simulation_config`](@ref)): another value, and a function with arguments, also optional or keyword ones (`get_config(N = 12)` is not called with its defaults).

```julia
included = String[]
config = load_config_file("configs/advection.jl"; included = included)
config.sources   # [".../references.jl", ".../advection.jl"]
included         # [".../advection.jl", ".../solvers.jl"]: every file that ran
```

### Source bundles

A copy of a configuration's code that runs on its own, e.g. next to an exported figure, is a *bundle*: [`bundle_sources`](@ref) copies the sources into a folder, and with `extra = included` the files they include themselves. Every file keeps its path relative to the folder all of them lie in, so relative `include`s find the copies. [`include_sources`](@ref) with `within = folder` (and `load_config_file` likewise) then runs the bundle and refuses an `include` of a file outside the folder before that file runs: what ran is what is in the bundle. Data files the code reads are not copied; keep them in a package, or read them relative to a folder you copy yourself.

```julia
names = bundle_sources(config.sources, "figures/fig1_sources"; extra = included)
sources = joinpath.("figures/fig1_sources", names.sources)          # the sources of the bundle, the configuration's file last
config = load_config_file(last(sources); within = "figures/fig1_sources")
```

What identifies a bundle is [`bundle_digest`](@ref): the SHA-256 digest of its files with their relative paths, the same for the originals and for any copy. A file of values that names a bundle can record the digest and compare it before the bundle runs, and a folder named after it (`advection-3fa9c2e1`) can be shared by every file with that code.

A configuration that a function of a package builds (without a file) is found again by the function's name: [`load_config_function`](@ref) resolves it in the target module, like solvers and references.

### Parameter values in files

A file of parameter values (PDEStudio's CSV export, a preset) holds each value as the literal [`param_literal`](@ref) writes, which [`str2val`](@ref) reads back with its type (`1.5f0`, `(nothing, 1.0)`, quoted text where needed). `val2str` is the text of the *identity* (what the hash is made of) and loses some of that. Values whose literal doesn't read back, structs, enums and containers holding one, are *objects* ([`is_param_object`](@ref)): a file can only hold their identity text, and they come from the configuration that the source files build.

## 5. Execution Options

```julia
run_all_simulations(config;
    force_overwrite = false,   # rerun and recompute everything
    calculate_stats = false,   # pass 2: evaluate registered statistics
    force_stats = false,       # recompute all statistics (solvers are not rerun)
    post_process    = true,    # pass 3: run `config.postprocess`
    force_postprocess = false, # run it on datasets it ran on already
    parallel        = false,   # pass 1 over Julia threads
    on_changed_sources = :warn,  # stored results of other source code: :warn, :recompute or :ignore
    dry_run         = false,   # only report what would run
)
```

It returns a [`RunSummary`](@ref): the tasks that ran, were cached, produced nothing or failed (with the error message), the results made with other source code, the outcome counts of the statistics and post-processing passes, and the data file of every task (`files`). It prints as a short report:

```text
RunSummary: 12 task(s) in 41.3 s: 2 ran, 9 cached, 1 failed
  stored: 11 of 12 result(s) (files)
  statistics: 2 ran, 10 cached
  post-processing: 2 ran, 10 skipped
  failed: N = 400, scheme = weno: DomainError with -0.1: …
```

With `dry_run = true` no solver, statistic or post-processor runs and nothing is written (the `sources` are still included); the summary lists what would run, and its `files` the data the configuration needs that is stored already (`nothing` for what would be computed). That makes it easy to work on a copy, e.g. on shared data that must not change:

```julia
s = run_all_simulations(config; dry_run = true)
work = mktempdir()                         # or a folder of your own
mkpath(joinpath(work, "data"))
for f in filter(!isnothing, s.files)       # the stored results (the file names keep their hashes)
    cp(f, joinpath(work, "data", basename(f)))
end
set_save_path!(work)                       # the copies are found under the same parameters
run_all_simulations(config; calculate_stats = true)   # computes only what is missing, into the copies
```

The configuration's code (`config.sources`, the post-processor and custom statistics) belongs with it; see [Source Files](#4.-Source-Files).

- Existing data is never recomputed unless `force_overwrite = true` (or `on_changed_sources = :recompute` for results made with other source code); statistics are only evaluated for datasets that miss them (or whose kept dimensions changed, or whose reference layer was evaluated with another reference). A run without a reference leaves the reference layer as it is (it can't evaluate errors); the reference is recorded as it was when the sources were included. When the reference layer is evaluated again, the post-processors run again. Statistics evaluated with the same reference whose code changed are handled by `on_changed_sources` (`:warn` keeps them as `:outdated`; if statistics are missing, e.g. newly registered ones, all of them are evaluated again with the current reference and reported as `:refreshed`, so the statistics of a file belong to one reference). `force_stats = true` recomputes the statistics only.
- A failing solver, statistic or post-processing step is logged with its parameters, listed in the summary, and the batch continues.
- Solvers may return `NoSimData()` (or `nothing`) when there is nothing to store.
- If a solver modifies its parameters, the result is still stored under the parameters of the task (with a warning), so it can always be found again.
- Functions defined while the pipeline runs (e.g. through `sources`) are called in the latest world age.
