# Statistics and Analytics

**PDEStudioCore.jl** features a multithreaded statistics pipeline. Instead of writing loops that average data over space or time, you register what a statistic keeps; the backend slices your Eulerian tensors or Lagrangian particle series accordingly, evaluates your function on every slice and stores the reduced data with the dataset.

Every dataset exposes its statistics through `data.stats`, a dictionary view in which `:Solution` is always present and always refers to `data.u`. Derived statistics live next to it:

```julia
data.stats[:Solution] === data.u   # true
data.stats[:l2error]                # a derived statistic
copy(data.stats)                    # a plain Dict snapshot
```

The global statistics registry starts empty, so the backend makes no assumptions about your model.

### Statistic layers

Every statistic belongs to one of three layers, by what produced it. Each layer is computed from the ones above it:

| Layer | What it holds | Evaluated again when |
| :--- | :--- | :--- |
| `:simulation` | the solution, what the solver attached (run time, volumes, time steps, …), statistics added by hand, and the registered statistics of the data alone (a `calc_stat` without the reference argument: mass, norms) | the solution changes (data statistics: also when the registry changes) |
| `:reference` | the registered statistics that use the reference (`calc_stat` with `ana`: errors) | another reference is configured, its code changed (see `on_changed_sources`), statistics are missing, or with `force_stats` |
| `:postprocess` | what post-processors added | the layers above change (a statistic evaluated, replaced or removed, also by hand; another reference); or the post-processor changed |

[`stat_layer`](@ref)`(data, name)` tells the layer of a statistic and [`layer_stats`](@ref)`(data, layer)` lists a layer; `data.stats` stays one dictionary with all of them. Statistic names are unique across the layers: a registered name that the solver, `add_stat!` or a post-processor produced is an error. The records of the layers are reserved entries of the dataset's metadata (`:stat_records`, `:postprocessed`), saved and loaded with it, so a dataset object always carries the records of the statistics it holds.

Without a reference, the reference layer is left as it is: its statistics are neither evaluated (a statistic that uses the reference has no value without one) nor removed. A statistic that isn't registered any more stays in its layer until the layer is evaluated afresh (another reference, or `force_stats`), so a run with a smaller registry doesn't remove what others evaluated. Files of earlier formats keep no statistic records this version reads: the statistics pass refuses them (see "Data of earlier versions" on the *Data* page). A registered name without any `calc_stat` method is an error.

## 1. Loading Presets

Predefined suites of statistics live in the `presets/` directory. For hyperbolic PDEs (mass, L1/L2 errors, …):

```julia
using PDEStudioCore
set_stat_preset!("hyperbolic")
```

## 2. Automated Integration (via `calc_stat`)

### Step A: Register the Statistic

Register the statistic's name and the dimensions to **retain**; all other dimensions are integrated out:

```julia
register_stat!(:custom_energy, :time)   # one value per time step
```

Valid kept dimensions are the aliases `:all` (pointwise field), `:space` (integrates out time), `:time` (integrates out space), a single dimension name such as `:x`, or a vector of names such as `[:x, :t]` (`Symbol[]` gives a single scalar). The statistic's array always has its axes in domain order, and [`get_kept_dims`](@ref) reports them in that order.

### Step B: Overload `calc_stat`

A statistic of the data alone takes no reference (the simulation layer: evaluated also without a reference, kept when
the reference changes):

```julia
function PDEStudioCore.calc_stat(::Val{:custom_energy}, fixed_coords, u, domain::DomainInfo)
    measure = get_integration_measure(:custom_energy, domain)   # e.g. dx * dy
    return sum(map(v -> abs2.(v), u) .* measure)   # (per component: u holds one SVector per point)
end
```

A statistic that uses the reference takes its values `ana` (the reference layer: evaluated only with a reference):

```julia
function PDEStudioCore.calc_stat(::Val{:custom_error}, fixed_coords, u, ana, domain::DomainInfo)
    measure = get_integration_measure(:custom_error, domain)
    return sum(map((v, a) -> abs.(v - a), u, ana) .* measure)
end
```

**Arguments**
*   `::Val{:name}`: the dispatch token of your statistic.
*   `fixed_coords`: the coordinates of the kept dimensions for the current slice (an `SVector`).
*   `u`: the numerical values of the slice (a flat vector of `SVector`s).
*   `ana`: the reference values of the slice (only in the form with the reference).
*   `domain`: the [`DomainInfo`](@ref), giving access to the spacing, bounds and registry.
*   `measure` (keyword, optional): the integration measure of the values in `u`, in at least `Float64`.

The function must return an `SVector` with one entry per field component, or a number (which then counts for every component).

A method that takes the keyword `measure` (also one with `kwargs...`) gets it on every call; a method without it is
called as above. `measure` is a number for grids and for particle data without volumes (what
[`get_integration_measure`](@ref) gives), and a vector with one weight per value of `u` for particle data with volumes
(see "Lagrangian Data" below). `sum(f.(u) .* measure)` is right for both, so a statistic that should integrate particle
data with its volumes takes the keyword (the presets do):

```julia
function PDEStudioCore.calc_stat(::Val{:custom_energy}, fixed_coords, u, domain::DomainInfo;
                                 measure = get_integration_measure(:custom_energy, domain))
    return sum(map(v -> abs2.(v), u) .* measure)
end
```

The integration measure is the product of the mean node spacings of the integrated dimensions, so `sum(u .* measure)` is a rectangle rule over all nodes. That is exact for periodic grids without the duplicate endpoint and harmless where the solution vanishes on the boundary, but on a grid that contains both endpoints of an axis it counts the boundary nodes fully: `u ≡ 1` on `[0, 1]` with `N` nodes integrates to `N/(N - 1)`. Convergence orders are unaffected; absolute masses and norms carry this `O(h)` offset.

### Step C: Evaluate

```julia
calculate_all_stats!(data, ref_func)     # ref_func(x::SVector{D}) -> exact value
calculate_all_stats!(data)               # the statistics of the data alone
```

[`calculate_all_stats!`](@ref) evaluates the registered statistics of the data alone that the dataset does not have yet (all of them with `force_overwrite = true`), and with `ref_func` all statistics that use the reference (it can't tell whether `ref_func` is the reference they were evaluated with), and saves the dataset (`save = false` keeps it in memory only). Statistics registered *after* a dataset was created are picked up, and a statistic whose kept dimensions changed is recomputed. Results that are entirely `NaN` are dropped and remembered as evaluated, so the pipeline does not reload the data for them again. The pipeline records which reference the reference layer was evaluated with and evaluates it again when another one is configured; `run_all_simulations(config; calculate_stats = true, force_stats = true)` recomputes every registered statistic without rerunning the solvers.

Converted and reference datasets (from `load_sim_data(p, :lagrangian)`, `resample_eulerian`, `generate_reference_simdata`, …) share the parameters of the native run. Their statistics are computed as usual, but they are never saved over the native data: `calculate_all_stats!` warns and keeps them in memory. Pass `save = false` for such datasets to skip the check.

### Lagrangian Data

On particle data, statistics can keep
- no dimension: one value over all particles and time steps,
- the time dimension: one value per time step,
- all dimensions: one value per particle (`u` and `ana` are 1-tuples).

Other combinations are skipped for Lagrangian data.

The measure of particle data is the particles' **volumes** where the data has them, else the **uniform** measure.

**Volumes.** A solver that knows the volumes of its particles stores them as the statistic `:volumes`, one value per
particle and time step (`add_stat!(data, :volumes, volumes, :all)` with one vector per step, for static data one such
vector in a vector). Then `Σ_p u_p V_p` is the integral: a statistic that keeps time gets the volumes of the step as its
`measure`, one that keeps no dimension (one call over all particles and time steps) gets each volume times the time
spacing, and one that keeps all dimensions gets 1. A field of ones has the total volume as its mass, and particles that
leave take their volume with them: a loss of particles shows in the mass. The volumes are used when they

- keep all dimensions (one value per particle and time step) and have, at every time step, exactly one value per
  particle;
- are the solver's data (from the solver or `add_stat!`), not a registered statistic (the statistics pass evaluates
  those);
- are finite and not negative at every particle with a finite position. The first component counts where the values
  are vectors (`add_stat!` stores numbers as vectors with the dataset's component count); a particle whose position
  isn't finite (one that left) weighs 0, whatever its volume.

Otherwise the whole dataset uses the uniform measure (never a mix of both), and `calculate_all_stats!` warns once with
the reason. Grid data never uses a statistic `:volumes`. Only a `calc_stat` with the keyword `measure` gets the volumes
(the presets have it); one without it integrates with what its `domain` gives, the uniform measure. Statistics
evaluated before the volumes were added, removed or changed are not evaluated again by themselves:
`calculate_all_stats!(data; force_overwrite = true)` (or `force_stats = true` in the pipeline) does that.

**Uniform measure.** Without volumes, the particles of a time step share the volume of the domain equally: a
statistic evaluated at step `n` gets a `domain` whose spatial spacing is the equivalent particle spacing
`(V / N_n)^(1/DS)` along every spatial axis, so the measure
`get_integration_measure(name, domain)` is `V / N_n`. `N_n` is the number of particles of step `n` with finite
positions. `V` is the volume of the box that `xmins`/`xmaxs` give (the physical domain) or, without them, of the
bounding box of the particles of the **first** time step. Identical particles at a step thus get the same measure
whatever they do at other steps, and a field of ones has the mass `V` at every step. Where the particle count doesn't
change over time and the particles stay in the box they start in (or with `xmins`/`xmaxs`), the measure is the
dataset's `domain.spacing` at every step. Notes:

- The box of a later step is deliberately not used: it is no measure of the domain. It grows with a numerical drift of
  the particles (so the measure would depend on the error it weights), one stray particle spans it, and the box of a
  rotating cloud changes with its orientation (the mass of a rigidly rotating square lattice would swing by a factor
  of 2). A cloud that really expands or contracts needs `xmins`/`xmaxs`, or the particle volumes (above).
- A first time step without volume (no particles yet, all on a line or a point) leaves the box of all time steps; a
  box without volume gives the spacing 1.
- The data doesn't record whether `xmins`/`xmaxs` were given: they count as given when the dataset's box differs from the
  box of all its particles (over all time steps). Bounds equal to that box can't be told apart from none.
- Particles that leave (fewer particles at a later step) leave their share to the others: the measure follows the
  count, not the loss. A loss shows in the mass with volumes (above).
- A statistic that keeps no dimension is one call over all particles and time steps, so it has one measure: that of
  the time step with the most particles (every step's, where the particle count doesn't change), times the time
  spacing.
- Particles made from a grid ([`convert_to_lagrangian`](@ref), Lagrangian references of
  [`generate_reference_simdata`](@ref)) and datasets built with a `DomainInfo` of one's own keep their
  `domain.spacing` at every step: this measure applies where `domain.spacing` is the one
  [`create_sim_data`](@ref) gives particles.
- Statistics of particle data stored by earlier versions keep their measure (the box of all time steps over the largest
  particle count)
  until they are computed again: `run_all_simulations(config; calculate_stats = true, force_stats = true)` (or
  `calculate_all_stats!(data, ref_func; force_overwrite = true)`) recomputes them.

## 3. Direct Injection (via `add_stat!`)

Some statistics do not fit the integration pipeline: the run time of a solver, a global quantity that needs the entire dataset, or values computed elsewhere. Attach them directly with [`add_stat!`](@ref), declaring the dimensions they keep:

```julia
add_stat!(data, :runtime, elapsed_seconds, Symbol[])          # scalar
add_stat!(data, :energy_history, energy_vector, :time)        # one value per time step
```

Numbers and arrays of numbers are converted to `SVector`s with the dataset's component count. Shapes are checked: against the kept axes for Eulerian data, and against the time steps and particle counts for Lagrangian data. Statistics added this way belong to the simulation layer (to the post-processing layer when a post-processor adds them) and are left alone by `calculate_all_stats!`; a registered name is refused (names are unique across the layers). `delete_stat!(data, :runtime)` removes one again, and `delete_stat!(:name)` removes a statistic from the global registry.

Assigning `data.stats[:name] = value` also works, but it does not record kept dimensions; prefer `add_stat!`.

### Using `add_stat!` in Post-Processing

A natural place for custom metrics is the post-processing function of a [`SimulationConfig`](@ref), which runs after the statistics pass. It sees the simulation and reference layers (e.g. volumes and errors, to compute volume-weighted errors) and adds statistics of its own; when those layers change, its statistics are dropped and it runs again:

```julia
function my_post_process(data)
    add_stat!(data, :global_maximum, maximum(v -> v[1], data.u), Symbol[])
    return true   # save the dataset
end

config = SimulationConfig(shared, methods, [:upwind]; postprocess = :my_post_process)
```

> **Note:** The kept dimensions recorded by `register_stat!`/`add_stat!` tell conversions and the **PDEStudio.jl** frontend how to slice and display a statistic.
