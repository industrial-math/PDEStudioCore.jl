# ==============================================================================
# --- Statistics: registry resolution, custom stats & the evaluation pipeline ---
# ==============================================================================

"""
    set_stat_preset!(name::AbstractString)

Loads a predefined set of statistics (registrations and `calc_stat` overloads) from `presets/<name>.jl`.

```julia-repl
julia> set_stat_preset!("hyperbolic")
```
"""
function set_stat_preset!(name::AbstractString)
    preset_path = joinpath(@__DIR__, "..", "presets", "$name.jl")
    if !isfile(preset_path)
        @error "Preset file not found: $preset_path"
        return false
    end
    Base.include(@__MODULE__, preset_path)
    @info "Successfully loaded stat preset: $name"
    return true
end

function _kept_dims(reg_val, domain::DomainInfo)
    if reg_val === :all
        return collect(domain.dim_keys)
    elseif reg_val === :space
        return Symbol[d for d in domain.dim_keys if d !== domain.time_dim]
    elseif reg_val === :time
        return domain.time_dim === nothing ? Symbol[] : Symbol[domain.time_dim]
    elseif reg_val isa Symbol  # a single dimension name
        return Symbol[d for d in domain.dim_keys if d === reg_val]
    elseif reg_val isa AbstractVector
        # domain order, i.e. the order of the dimensions of the statistic's array
        return Symbol[d for d in domain.dim_keys if d in reg_val]
    end
    return Symbol[]
end

_kept_indices(kept::AbstractVector{Symbol}, domain::DomainInfo) =
    sort!(Int[i for (i, d) in enumerate(domain.dim_keys) if d in kept])

"""
    get_kept_dims(stat::Symbol, domain::DomainInfo)

Resolves the registry entry of `stat` (aliases `:all`, `:space`, `:time`, a dimension name or a
vector of names) into the dimension names it keeps, in domain order (the order of the dimensions of
the statistic's array, whatever order the registry lists them in). `:Solution` always keeps all dimensions.
"""
function get_kept_dims(stat::Symbol, domain::DomainInfo)
    stat === :Solution && return collect(domain.dim_keys)
    return _kept_dims(get(domain.stat_registry, stat, Symbol[]), domain)
end

"""
    get_kept_indices(stat::Symbol, domain::DomainInfo)

Sorted indices (into `domain.dim_keys`) of the dimensions kept by `stat`.
"""
get_kept_indices(stat::Symbol, domain::DomainInfo) = _kept_indices(get_kept_dims(stat, domain), domain)

"""
    get_integration_measure(stat::Symbol, domain::DomainInfo)

Product of the spacings of all dimensions that `stat` integrates out (e.g. `dx * dy`). For grids and for particle data
without volumes it is the measure the statistics pass gives a statistic (the `domain` it passes to `calc_stat` has the
spacing of the time step, see "Lagrangian Data" in the manual). Particle data with volumes (a statistic `:volumes`) has
one weight per particle: a `calc_stat` gets that measure through its keyword `measure` (see [`calc_stat`](@ref)).
"""
function get_integration_measure(stat::Symbol, domain::DomainInfo{D, T}) where {D, T}
    kept = get_kept_dims(stat, domain)
    measure = one(T)
    for d in 1:D
        domain.dim_keys[d] in kept || (measure *= domain.spacing[d])
    end
    return measure
end

# For statistics (the presets): `get_integration_measure` and the sums `∑ f(v) * measure` over the field values `v`
# (and the reference's `a`) in at least Float64 (`_wide`), so the squares and sums of Float16 data don't overflow where
# the result doesn't. Float64 data is summed exactly as `sum(map(...))`. `_narrow` converts a result back to the data's
# precision. A vector `measure` (particle volumes, see `calc_stat`) has one weight per value: `∑ f(v_p) * measure[p]`.
_wide_measure(stat::Symbol, domain::DomainInfo{D, T}) where {D, T} =
    (kept = get_kept_dims(stat, domain); prod((_wide(domain.spacing[d]) for d in 1:D if !(domain.dim_keys[d] in kept)); init = _wide(one(T))))
function _wide_sum(f, u, measure)
    isempty(u) && return zero(f(_wide.(zero(eltype(u)))) .* measure)
    return sum(map(v -> f(_wide.(v)) .* measure, u))
end
function _wide_sum(f, u, ana, measure)
    isempty(u) && return zero(f(_wide.(zero(eltype(u))), _wide.(zero(eltype(u)))) .* measure)
    return sum(map((v, a) -> f(_wide.(v), _wide.(a)) .* measure, u, ana))
end
function _wide_sum(f, u, measure::AbstractVector)
    _check_weights(u, measure)
    isempty(u) && return zero(f(_wide.(zero(eltype(u)))) .* _wide(zero(eltype(measure))))
    return sum(map((v, w) -> f(_wide.(v)) .* _wide(w), u, measure))
end
function _wide_sum(f, u, ana, measure::AbstractVector)
    _check_weights(u, measure)
    isempty(u) && return zero(f(_wide.(zero(eltype(u))), _wide.(zero(eltype(u)))) .* _wide(zero(eltype(measure))))
    return sum(map((v, a, w) -> f(_wide.(v), _wide.(a)) .* _wide(w), u, ana, measure))
end
_check_weights(u, measure::AbstractVector) = length(measure) == length(u) || throw(DimensionMismatch(
    "the measure has $(length(measure)) weights for $(length(u)) values: a vector measure has one weight per value"))
_narrow(u, x) = map(eltype(eltype(u)), x)
# The L2 norm `sqrt(∑ g(v)² * measure)` per component (`g` gives the magnitudes, e.g. `abs.(v - a)`) for a measure
# that is zero or a normal float (`_l2_stat` checks it): as `_wide_sum` where nothing in the sum overflows, underflows
# or is subnormal (bit-identical to the plain formula there), else with the values scaled by their largest magnitude.
# A component with an undefined (NaN) value is NaN.
function _wide_l2(g, measure, us...)
    sq(vs...) = abs2.(g(vs...))
    s = sqrt.(_wide_sum(sq, us..., measure))
    isempty(first(us)) && return s
    mags = map((vs...) -> g(map(v -> _wide.(v), vs)...), us...)
    nanmax(x, y) = isnan(x) ? y : isnan(y) ? x : max(x, y)
    m = reduce((a, b) -> map(nanmax, a, b), mags)                    # (per component, the largest magnitude)
    undefined = reduce((a, b) -> a .| b, map(v -> isnan.(v), mags))   # (per component, whether a value is NaN)
    F = eltype(m)
    measure_ok = measure >= floatmin(F)
    # (the plain sum is exact to rounding with a normal measure, a largest magnitude whose square is far above floatmin
    # (the smaller squares can't matter then) and a normal result)
    fast(a, c) = measure_ok && isfinite(a) && a >= sqrt(floatmin(F)) && isfinite(c) && c >= sqrt(floatmin(F) / eps(F))
    all(map(fast, s, m)) && return s
    m1 = map(x -> isfinite(x) && !iszero(x) ? x : one(x), m)
    # (√measure times the norm of the scaled values first: a normal number, as the norm is between 1 and √n; then one
    # product with the largest magnitude, rounded once: the result is a subnormal or Inf only if the norm itself is)
    scaled = m1 .* (sqrt(measure) .* sqrt.(_wide_sum((vs...) -> abs2.(g(vs...) ./ m1), us..., one(F))))
    return map((a, b, c, u) -> u || !isfinite(c) ? a : iszero(c) ? zero(a) : fast(a, c) ? a : b, s, scaled, m, undefined)
end
# With one weight per value (not negative): the norm of the magnitudes `g(v_p) * √w_p` with the measure 1, so the
# weights stay inside the sum and the rescaling above applies to the weighted magnitudes. (A weighted magnitude that
# overflows makes the norm overflow too; one that underflows is negligible unless the norm itself is near subnormal.)
function _wide_l2(g, measure::AbstractVector, us...)
    _check_weights(first(us), measure)
    all(w -> !(w < 0), measure) || throw(ArgumentError("the L2 norm needs weights that aren't negative"))
    isempty(measure) && return _wide_l2(g, _wide(one(eltype(measure))), us...)
    weighted = map((vs...) -> g(map(v -> _wide.(v), Base.front(vs))...) .* sqrt(_wide(last(vs))), us..., measure)
    return _wide_l2(identity, one(eltype(eltype(weighted))), weighted)
end
# The L2 norm of a registered statistic. Its integration measure, the product of the spacings of the dimensions it
# integrates out, must stay in the range of normal floats (or be zero) while it is formed: outside it the norm can't be
# computed reliably, and that is an error (grids with such spacings aren't supported by the L2 statistics). `measure`:
# the one `calc_stat` got (a number is the product of the spacings; a vector holds a weight per value, see `_wide_l2`).
function _l2_stat(g, stat::Symbol, domain::DomainInfo{D, T}, us...; measure = nothing) where {D, T}
    measure isa AbstractVector && return _wide_l2(g, measure, us...)
    kept = get_kept_dims(stat, domain)
    p, zero_spacing = _wide(one(T)), false
    for d in 1:D
        domain.dim_keys[d] in kept && continue
        h = _wide(domain.spacing[d])
        zero_spacing |= iszero(h)   # (a spacing of zero: the measure is zero, exactly)
        p *= h
        (zero_spacing || (isfinite(p) && p >= floatmin(p))) || throw(ArgumentError(
            "the integration measure of :$stat (the product of the spacings of the dimensions it integrates out, " *
            "$(Tuple(domain.spacing[i] for i in 1:D if !(domain.dim_keys[i] in kept)))) leaves the range of " *
            "$(typeof(p)): the L2 statistics need it, and its partial products, between floatmin and floatmax"))
    end
    measure === nothing && return _wide_l2(g, _wide_measure(stat, domain), us...)
    (iszero(measure) || (isfinite(measure) && measure >= floatmin(_wide(measure)))) || throw(ArgumentError(
        "the integration measure $measure of :$stat leaves the range of normal floats: the L2 statistics need it " *
        "between floatmin and floatmax"))
    return _wide_l2(g, _wide(measure), us...)
end

# --- add_stat! ---------------------------------------------------------------

_stat_value(v::Real, ::Val{M}, ::Type{T}) where {M, T} = SVector{M, T}(ntuple(_ -> T(v), Val(M)))
_stat_value(v::SVector{M, <:Real}, ::Val{M}, ::Type{T}) where {M, T} = SVector{M, T}(v)
_stat_value(v::AbstractArray{<:Real}, m::Val{M}, ::Type{T}) where {M, T} = map(x -> _stat_value(x, m, T), v)
# Per-particle scalar fields (one `Vector` per time step); SVector elements are left untouched.
_stat_value(v::AbstractVector{<:Vector{<:Real}}, m::Val{M}, ::Type{T}) where {M, T} =
    Vector{SVector{M, T}}[_stat_value(step, m, T) for step in v]
_stat_value(v, ::Val{M}, ::Type{T}) where {M, T} = v

function _check_stat_shape(data::ESimData, name::Symbol, value, kept::Vector{Symbol})
    (value isa AbstractArray && !(value isa SVector)) || return nothing
    idx = _kept_indices(kept, data.domain)
    expected = Tuple(length(data.axes[i]) for i in idx)
    size(value) == expected || throw(DimensionMismatch(
        "statistic :$name has size $(size(value)), but the dimensions it keeps $(Tuple(kept)) have lengths $expected"))
    return nothing
end
# Per-particle fields need one entry per particle and time step; time series one entry per step.
_is_particle_field(value, data::LSimData) = value isa AbstractVector{<:AbstractVector} &&
    length(value) == length(data.x) && all(n -> length(value[n]) == length(data.x[n]), eachindex(value))

function _check_stat_shape(data::LSimData, name::Symbol, value, kept::Vector{Symbol})
    if length(kept) == length(data.domain.dim_keys)
        _is_particle_field(value, data) || throw(DimensionMismatch(
            "statistic :$name keeps all dimensions, so it needs one vector per time step with one entry per particle"))
    elseif has_time(data) && kept == [data.domain.time_dim] && value isa AbstractVector && !(value isa SVector)
        length(value) == length(data.t) || throw(DimensionMismatch(
            "time series :$name has $(length(value)) entries, but the data has $(length(data.t)) time steps"))
    end
    return nothing
end
_check_stat_shape(::AbstractSimData, ::Symbol, value, kept) = nothing

"""
    add_stat!(data::AbstractSimData, name::Symbol, value, kept_dims)

Attaches a pre-computed statistic and records the dimensions it keeps (`:all`, `:space`, `:time`,
dimension names, or `Symbol[]` for a scalar) so that conversions and frontends can slice it.
Numbers and arrays of numbers are converted to `SVector`s with the dataset's component count, and
shapes are checked against the kept axes (Eulerian) or time steps and particles (Lagrangian); a single value needs
`kept_dims = Symbol[]`.

The particle volumes of a solver, `add_stat!(data, :volumes, volumes, :all)` on particle data (one vector per time step
with one volume per particle; for static data one such vector in a vector), are the integration measure of its
statistics (see "Lagrangian Data" in the manual). Statistics evaluated before are not evaluated again when the volumes
are added, removed or changed afterwards: `calculate_all_stats!(data; force_overwrite = true)` does that.

Statistic names are unique: a registered name is refused (the statistics pass evaluates it). Added by a solver, by
hand or by a post-processor, the statistic belongs to the simulation layer, or to the post-processing layer when a
post-processor added it (see [`stat_layer`](@ref)).
"""
function add_stat!(sim_data::AbstractSimData{D, DS, M, T}, name::Symbol, value, kept_dims) where {D, DS, M, T}
    name === :Solution && throw(ArgumentError("use `data.u = ...` (or `data.stats[:Solution] = ...`) to replace the solution"))
    reg_val = _registry_value(kept_dims)
    stored = _stat_value(value, Val(M), T)
    kept = _kept_dims(reg_val, sim_data.domain)
    # (a single value has no entry per coordinate of the dimensions it would keep)
    isempty(kept) || !(stored isa SVector || stored isa Number) || throw(DimensionMismatch(
        "statistic :$name keeps the dimensions $(Tuple(kept)), so it needs one value per coordinate of them (an " *
        "array, or one vector per time step for particle fields), got a single value; use `Symbol[]` (or `:none`) for a scalar"))
    _check_stat_shape(sim_data, name, stored, kept)
    haskey(get_stat_registry(), name) && throw(ArgumentError(
        "the statistic :$name is registered (the statistics pass evaluates it); statistic names are unique across the " *
        "layers (simulation, reference, post-processing): add it under another name"))
    sim_data.domain.stat_registry[name] = reg_val
    _raw_stats(sim_data)[name] = stored
    @info "Added custom stat '$name' keeping dimensions: $reg_val"
    return stored
end

function delete_stat!(data::AbstractSimData, name::Symbol)
    name === :Solution && throw(ArgumentError(":Solution is the dataset's `u` field and cannot be removed."))
    delete!(_raw_stats(data), name)
    delete!(data.domain.stat_registry, name)
    return data
end

"""
    calc_stat(::Val{name}, fixed_coords, u, domain; measure)
    calc_stat(::Val{name}, fixed_coords, u, ana, domain; measure)

Extension point for statistics registered with [`register_stat!`](@ref). Called once per retained
slice: `fixed_coords` holds the coordinates of the kept dimensions, `u`/`ana` iterate the numerical
and reference values of the slice. A statistic of the data alone (mass, norms) defines the method without `ana`: it
belongs to the simulation layer, is evaluated also without a reference and is kept when the reference changes. A
statistic with `ana` uses the reference: it belongs to the reference layer and is only evaluated with a reference
(see [`stat_layer`](@ref)). Must return an `SVector{M}` (or a number); `NaN`s remove the statistic. A registered statistic without a
method is an error (the statistics of the dataset fail and are tried again on the next run), not a silent `NaN`.

The keyword `measure` is optional: a method that takes it (also one with `kwargs...`) gets it on every call, a method
without it is called without it. It is the integration measure of the values in `u`, in at least `Float64`, so that
`sum(f.(u) .* measure)` integrates `f` over the slice:

- a number for grids and for particle data without volumes, as [`get_integration_measure`](@ref)`(name, domain)`
  gives it (1 for a statistic that keeps all dimensions);
- for particle data with volumes (a statistic `:volumes`, see "Lagrangian Data" in the manual) a vector with one weight
  per value of `u`: the particle's volume times the spacing of every other dimension the statistic integrates out (a
  statistic that keeps time gets the volumes of the step; one that keeps no dimension, a single call over the
  particles of all steps, gets each volume times the time spacing). A statistic that keeps all dimensions gets 1.

Without the keyword, a statistic integrates with what `domain` gives (the uniform measure for particle data). Example:

```julia
register_stat!(:energy, :time)
PDEStudioCore.calc_stat(::Val{:energy}, fixed, u, domain; measure = get_integration_measure(:energy, domain)) =
    sum(map(v -> abs2.(v), u) .* measure) ./ 2
```
"""
calc_stat(::Val{name}, fixed_coords, u, ana, domain) where {name} = throw(ArgumentError(
    "the statistic :$name is registered (`register_stat!`), but has no `calc_stat(::Val{:$name}, fixed_coords, u, ana, " *
    "domain)` method (a missing `include`, a typo in the name, or a preset loaded later?)"))
# (the generic method above, the only one at this point: `_stat_kind` doesn't count it as an implementation)
const _CALC_STAT_FALLBACK = only(methods(calc_stat))

"""
    is_all_nan(val)

`true` if every value of a statistic (scalar `SVector`, array or per-particle series) is NaN, every component of
every entry: a statistic defined for some components only (e.g. a relative error where one component of the reference
is zero) is kept.
"""
function is_all_nan(val)
    if val isa Vector{<:Vector}
        return all(step -> all(svec -> all(isnan, svec), step), val)
    elseif val isa SVector
        return all(isnan, val)
    elseif val isa AbstractArray
        return all(svec -> all(isnan, svec), val)
    end
    return false
end

"""
    remove_nan_stats!(stats::AbstractDict)

Removes every statistic whose values are all `NaN` (`:Solution` is never removed).
"""
function remove_nan_stats!(stats::AbstractDict)
    for name in [k for (k, v) in stats if k !== :Solution && is_all_nan(v)]
        @info "Removing statistic :$name because all values are NaN (no reference data)."
        delete!(stats, name)
    end
    return stats
end

"""
    calculate_all_stats!(sim_data::AbstractSimData, ref_func = nothing; force_overwrite = false, save = true)

Evaluates the registered statistics (see [`register_stat!`](@ref)) that the dataset doesn't have yet (all of them with
`force_overwrite = true`), in their layers (see [`stat_layer`](@ref)): the statistics of the data alone (a `calc_stat`
without the reference argument) always; the statistics that use the reference only with `ref_func`, the exact solution
(`ref_func(x)` at the spacetime point `x::SVector{D}`, evaluated once per node/particle): this function can't tell
whether `ref_func` is the reference they were evaluated with, so it evaluates all of them again. Statistics that come out
all-`NaN` are dropped (and remembered as evaluated). When the statistics change (one evaluated, replaced or removed),
the statistics of the post-processing layer are dropped (they were computed from them; the pipeline runs the
post-processors again). A registered name that the dataset has from the solver, from [`add_stat!`](@ref) or from a post-processor is an
error: statistic names are unique.
With `save = true` the dataset is saved when anything changed, unless the dataset is derived (a conversion, a resampled
grid or a reference dataset; `data.metadata[:derived]`) or the file for its parameters holds a different solution: such
a dataset shares the parameters (and hash) of the native run, so saving it would replace, or pass for, the native data.
Then nothing is saved and a warning is logged. Like [`save_sim_data`](@ref), saving normalises `sim_data.params`.
Returns `sim_data`.
"""
calculate_all_stats!(sim_data::NoSimData, ref_func = nothing; kwargs...) = sim_data

function calculate_all_stats!(sim_data::AbstractSimData, ref_func = nothing; force_overwrite::Bool = false, save::Bool = true)
    _calculate_all_stats!(sim_data, ref_func, ref_func === nothing ? nothing : "", force_overwrite, save, false)
    return sim_data
end

# `reference`: the record of the reference (`_reference_record`; "" for an unknown one), `nothing` without one: the
# reference layer is left as it is. `known_native = true`: `sim_data` was just loaded as "raw" from its file (the
# pipeline), so the comparison with the stored solution can be skipped. Returns the outcome (`_StatPlan.status`).
function _calculate_all_stats!(sim_data::AbstractSimData, ref_func, reference::Union{Nothing, AbstractString},
                               force_overwrite::Bool, save::Bool, known_native::Bool; on_changed::Symbol = :recompute)
    _drop_stale_layers!(sim_data)
    md = sim_data.metadata
    registry = get_stat_registry()
    plan = _plan_stats(_stat_records(md), _post_records(md), keys(_raw_stats(sim_data)), sim_data.domain.stat_registry,
                       registry, reference; force = force_overwrite, on_changed = on_changed)
    plan.error === nothing || throw(ArgumentError(plan.error))
    _apply_stat_plan!(sim_data, plan, ref_func, reference, registry) && save && _save_stats(sim_data, known_native)
    return plan.status
end

# A reference factory not called yet: `make()` builds the reference function, only if reference statistics are due
struct _LazyReference{F}
    make::F
end

# Carries out a plan on the dataset (statistics and records); whether anything changed
function _apply_stat_plan!(data::AbstractSimData, plan::_StatPlan, ref_func, reference, registry::AbstractDict)
    _has_work(plan) || return false
    md, raw, reg = data.metadata, _raw_stats(data), data.domain.stat_registry
    r = _stat_records(md)
    sim, ref = r[:simulation], get(r, :reference, nothing)
    if plan.cascade   # (computed from what changes now: the post-processors run again)
        foreach(k -> delete!(raw, k), _post_keys(_post_records(md)))
        delete!(md, :postprocessed)
    end
    _resolve_ref = () -> ref_func isa _LazyReference ? (ref_func = ref_func.make()) : ref_func
    function drop!(layer, names)
        for n in names
            delete!(raw, n)
            haskey(registry, n) || delete!(reg, n)
        end
        layer[:evaluated] = setdiff(layer[:evaluated], names)
        layer[:empty] = setdiff(layer[:empty], names)
    end
    drop!(sim, plan.sim_stale)
    ref === nothing || drop!(ref, plan.ref_stale)
    for n in union(plan.sim_due, plan.ref_due)
        reg[n] = registry[n] isa Vector ? copy(registry[n]) : registry[n]
    end
    # The particle volumes as the integration measure, if the data has usable ones (once per pass: all statistics of
    # the dataset use the same measure)
    volumes, unusable = isempty(plan.sim_due) && isempty(plan.ref_due) ? (nothing, nothing) : _particle_volumes(data)
    unusable === nothing || @warn "The statistic :volumes of this particle data isn't used as the integration measure: " *
        "$unusable. The statistics use the uniform measure (the domain's volume over the particle count)."
    # `invokelatest`: `calc_stat` methods and references defined after the caller started (e.g. by `set_stat_preset!`
    # inside a function) are visible
    function evaluate!(layer, names, u_ana)
        for n in names
            result = Base.invokelatest(_calc_stat!, data, u_ana, n, volumes)
            if result === nothing || is_all_nan(result)   # (no result: not defined for this kind of data, or all NaN)
                delete!(raw, n)
                push!(layer[:empty], n)
            else
                raw[n] = result
                layer[:empty] = setdiff(layer[:empty], [n])
            end
        end
        layer[:evaluated] = _names(union(layer[:evaluated], names))
        layer[:empty] = _names(layer[:empty])
    end
    evaluate!(sim, plan.sim_due, nothing)
    if plan.fresh || !isempty(plan.ref_due)
        plan.fresh && (ref = Dict{Symbol, Any}(:record => String(reference), :evaluated => Symbol[], :empty => Symbol[]))
        u_ana = isempty(plan.ref_due) ? nothing : Base.invokelatest(generate_pointwise_reference, data, _resolve_ref())
        evaluate!(ref, plan.ref_due, u_ana)
    end
    r[:simulation] = sim
    ref === nothing || (r[:reference] = ref)
    r[:solution] = _solution_hex(data)
    r[:params] = _params_hash(data)
    md[:stat_records] = r
    return true
end

# Saves a dataset whose statistics changed, unless it isn't the native data of its parameters
function _save_stats(sim_data::AbstractSimData, known_native::Bool)
    path = _find_file(sim_data.params)
    derived = get(sim_data.metadata, :derived, nothing)
    if !known_native && derived !== nothing
        # (also without a file: stored, it would pass for the solver's result and the run would be "cached")
        @warn "Statistics were not saved: this is a $derived dataset (it shares the parameters of a native run " *
              "without being one). Pass `save = false` for derived datasets, or use " *
              "`save_sim_data(data; overwrite = true)` to store it as the data of these parameters."
    elseif path !== nothing && !known_native && !_is_native_representation(path, sim_data)
        @warn "Statistics were not saved: the file for these parameters holds a different solution " *
              "(a converted or reference dataset, or data changed after loading). Pass `save = false` for " *
              "derived datasets, or use `save_sim_data(data; overwrite = true)` to replace the stored data."
    else
        # (the same data rewritten: it keeps the pipeline's entries of the stored metadata, see `_carry_metadata!`)
        path !== nothing && _carry_metadata!(sim_data, path)
        _save_sim_data(sim_data, true, false, Dict{String, Any}())
    end
    return nothing
end

# ==============================================================================
# --- Eulerian reductions ---
# ==============================================================================

@inline function _extract_coords(axes, kept_idx, I, ::Val{L}, ::Type{T}) where {L, T}
    return SVector{L, T}(ntuple(d -> axes[kept_idx[d]][I[d]], Val(L)))
end

# A statistic of the data alone (no reference: `u_ana === nothing`) has a `calc_stat` without the reference argument.
# With a `measure` (not `nothing`: the method takes the keyword, `_takes_measure`) it is passed as the keyword.
@inline _call_stat(stat, fixed, u, ::Nothing, domain) = calc_stat(stat, fixed, u, domain)
@inline _call_stat(stat, fixed, u, ana, domain) = calc_stat(stat, fixed, u, ana, domain)
@inline _call_stat(stat, fixed, u, ana, domain, ::Nothing) = _call_stat(stat, fixed, u, ana, domain)
@inline _call_stat(stat, fixed, u, ::Nothing, domain, ::Nothing) = calc_stat(stat, fixed, u, domain)
@inline _call_stat(stat, fixed, u, ::Nothing, domain, measure) = calc_stat(stat, fixed, u, domain; measure)
@inline _call_stat(stat, fixed, u, ana, domain, measure) = calc_stat(stat, fixed, u, ana, domain; measure)

# Whether the `calc_stat` method a call with these arguments dispatches to takes the keyword `measure` (also a method
# with `kwargs...`), in the current world. Decided once per statistic, with the types of its calls.
function _takes_measure(stat::Val, fixed, u, ana, domain)
    args = ana === nothing ? Tuple{typeof(stat), typeof(fixed), typeof(u), typeof(domain)} :
                             Tuple{typeof(stat), typeof(fixed), typeof(u), typeof(ana), typeof(domain)}
    return hasmethod(calc_stat, args, (:measure,))
end
@inline _slice_at(::Nothing, i) = nothing
@inline _slice_at(slices, i) = vec(slices[i])

# The statistic is passed as `Val{S}` so that the loop body is compiled once per statistic and the
# user's `calc_stat` method is dispatched statically instead of once per slice.
function _batch_stat_calc!(res, u_slices, ana_slices, axes, kept_idx, domain, stat::Val, ::Val{L}, ::Val{M},
                           ::Type{T}, measure = nothing) where {L, M, T}
    cart = CartesianIndices(u_slices)
    @batch for i in eachindex(u_slices)
        I = cart[i]
        fixed_coords = _extract_coords(axes, kept_idx, I, Val(L), T)
        res[i] = _as_svector(_call_stat(stat, fixed_coords, vec(u_slices[i]), _slice_at(ana_slices, i), domain, measure),
                             Val(M), T)
    end
    return res
end

"""
    _calc_stat!(sim_data, u_ana, stat_name[, volumes])

Internal: slices the data along the kept dimensions of `stat_name` and evaluates `calc_stat` on
every slice (multithreaded). Every result is converted to an `SVector{M, T}` (numbers are
broadcast over the components). Returns `nothing` if the kept dimensions are not supported.
`volumes`: the particle volumes as the integration measure (`_particle_volumes`), `nothing` for the uniform one.
"""
function _calc_stat!(sim_data::ESimData, u_ana, stat_name::Symbol, volumes = nothing)
    # `Val(stat_name)` is a runtime value: this is the one dynamic dispatch, the kernels below are specialised.
    return _calc_stat_eulerian(sim_data, u_ana, Val(stat_name), get_kept_indices(stat_name, sim_data.domain))
end

function _calc_stat_eulerian(sim_data::ESimData{D, DS, M, T}, u_ana, stat::Val{S}, kept_idx::Vector{Int}) where {D, DS, M, T, S}
    domain = sim_data.domain
    if isempty(kept_idx)  # scalar
        u, ana = vec(sim_data.u), u_ana === nothing ? nothing : vec(u_ana)
        measure = _takes_measure(stat, SVector{0, T}(), u, ana, domain) ? _wide_measure(S, domain) : nothing
        return _as_svector(_call_stat(stat, SVector{0, T}(), u, ana, domain, measure), Val(M), T)
    end
    L = length(kept_idx)
    res = Array{SVector{M, T}, L}(undef, ntuple(d -> length(sim_data.axes[kept_idx[d]]), L)...)
    u_slices = eachslice(sim_data.u, dims = Tuple(kept_idx))
    ana_slices = u_ana === nothing ? nothing : eachslice(u_ana, dims = Tuple(kept_idx))
    takes = !isempty(u_slices) && _takes_measure(stat, zero(SVector{L, T}), vec(first(u_slices)), _slice_at(ana_slices, 1),
                                                 domain)
    _batch_stat_calc!(res, u_slices, ana_slices, sim_data.axes, kept_idx, domain, stat, Val(L), Val(M), T,
                      takes ? _wide_measure(S, domain) : nothing)
    return res
end

# ==============================================================================
# --- Lagrangian reductions ---
# ==============================================================================

# The integration measure of particle data: the particles of a time step share the volume V of the domain equally, so
# the measure of step n is V / N_n, as the equivalent spacing (V / N_n)^(1/DS) along every spatial axis. N_n is the
# step's number of particles with finite positions. V is the volume of the box given with bound overrides
# (`xmins`/`xmaxs`, the physical domain) or, without them, of the box of the first time step's particles: the box of a
# later step is no measure of the domain (it grows with a drift of the particles, one stray particle spans it, and the
# box of a rotating cloud changes with its orientation, by a factor of 2 for a square). A first step without volume
# (no particles yet, all on a line or a point) leaves the dataset's box, that of all steps; a box without volume
# gives the spacing 1, as in `create_sim_data`. The data doesn't record whether bounds were given: they were when the
# dataset's box isn't the box of all its particles (overrides equal to that box can't be told apart from none). Data
# whose spatial spacing isn't the one `create_sim_data` gives particles (conversions of grids, references on a grid,
# a `DomainInfo` of one's own) keeps its spacing at every step. Returns one domain per time step (the dataset's time
# spacing), the same object for all where the measure is the dataset's.
function _step_domains(data::LSimData{D, DS, M, T}) where {D, DS, M, T}
    domain, x = data.domain, data.x
    smins, smaxs = ntuple(d -> domain.mins[d], Val(DS)), ntuple(d -> domain.maxs[d], Val(DS))
    dx = _equivalent_spacing(smins, smaxs, max(1, maximum(length, x; init = 0)), T)
    all(d -> domain.spacing[d] == dx, 1:DS) || return fill(domain, length(x))
    lo, hi = _particle_bounds(x)
    box = (smins, smaxs)
    if smins == Tuple(lo) && smaxs == Tuple(hi) && !isempty(x)   # (no bounds given: the box of the first time step)
        lo1, hi1 = _particle_bounds(view(x, 1:1))
        all(hi1 .> lo1) && (box = (Tuple(lo1), Tuple(hi1)))
    end
    return map(eachindex(x)) do n
        dx_n = _equivalent_spacing(box..., max(1, count(p -> all(isfinite, p), x[n])), T)
        dx_n == dx && return domain
        return _copy_domain(domain; spacing = SVector{D, T}(ntuple(d -> d <= DS ? dx_n : domain.spacing[d], Val(D))))
    end
end

# The particle volumes of a dataset as its integration measure: `(volumes, nothing)` with one vector per time step (the
# first component of the statistic `:volumes`, in at least Float64; 0 for a particle whose position isn't finite, it
# isn't in the domain), `(nothing, reason)` where a statistic `:volumes` can't be used, `(nothing, nothing)` without
# one (and for grids: they never use it). Usable volumes keep all dimensions (one value per particle and time step),
# are the solver's data (not a registered statistic, which the statistics pass evaluates) and are finite and not
# negative at the particles with finite positions.
_particle_volumes(::AbstractSimData) = nothing, nothing
function _particle_volumes(data::LSimData{D, DS, M, T}) where {D, DS, M, T}
    haskey(_raw_stats(data), :volumes) || return nothing, nothing
    value, domain = _raw_stats(data)[:volumes], data.domain
    haskey(get_stat_registry(), :volumes) && return nothing, "it is a registered statistic (evaluated by the statistics " *
        "pass); the volumes come from the solver's data"
    length(get_kept_dims(:volumes, domain)) == length(domain.dim_keys) || return nothing, "it doesn't keep all " *
        "dimensions (kept: $(repr(get(domain.stat_registry, :volumes, nothing)))); it needs one value per particle and time step"
    (_is_particle_field(value, data) && all(s -> eltype(s) <: Union{Real, SVector{<:Any, <:Real}}, value)) ||
        return nothing, "it has no value per particle at every time step (one vector per step with one entry per particle)"
    W = typeof(_wide(zero(T)))
    volumes = map(eachindex(data.x)) do n
        W[all(isfinite, p) ? _wide(first(v)) : zero(W) for (p, v) in zip(data.x[n], value[n])]
    end
    for n in eachindex(volumes), (p, v) in enumerate(volumes[n])
        (isfinite(v) && v >= 0) || return nothing, "the volume of particle $p at time step $n is $v (a particle with a " *
            "finite position needs a finite volume that isn't negative)"
    end
    return volumes, nothing
end

function _calc_stat!(sim_data::LSimData, u_ana, stat_name::Symbol, volumes = first(_particle_volumes(sim_data)))
    return _calc_stat_lagrangian(sim_data, u_ana, Val(stat_name), get_kept_dims(stat_name, sim_data.domain), volumes)
end

# The measure of the values of a statistic of particle data, for `calc_stat`s that take it (`takes`, else `nothing`):
# with volumes their weights, else the number the step's domain gives (as `get_integration_measure`)
_step_measure(takes::Bool, ::Nothing, S::Symbol, steps, n) = takes ? _wide_measure(S, steps[n]) : nothing
_step_measure(takes::Bool, volumes::AbstractVector, S::Symbol, steps, n) = takes ? volumes[n] : nothing

function _calc_stat_lagrangian(sim_data::LSimData{D, DS, M, T}, u_ana, stat::Val{S}, kept::Vector{Symbol},
                               volumes = nothing) where {D, DS, M, T, S}
    domain = sim_data.domain
    u = sim_data.u
    t = sim_data.t
    Nt = length(t)
    steps = _step_domains(sim_data)   # (the integration measure at each time step: the domain over its particles)

    if isempty(kept)  # scalar over all particles (and time steps)
        # (one call, so one uniform measure: that of the time step with the most particles, which is every step's where
        # the particle count doesn't change; with volumes each particle's volume, times the time spacing)
        d = isempty(steps) ? domain : steps[findmin(s -> s.spacing[1], steps)[2]]
        all_u, all_ana = reduce(vcat, u), u_ana === nothing ? nothing : reduce(vcat, u_ana)
        measure = !_takes_measure(stat, SVector{0, T}(), all_u, all_ana, d) ? nothing :
                  volumes === nothing ? _wide_measure(S, d) :
                  D > DS ? reduce(vcat, volumes) .* _wide(domain.spacing[D]) : reduce(vcat, volumes)
        return _as_svector(_call_stat(stat, SVector{0, T}(), all_u, all_ana, d, measure), Val(M), T)
    elseif D > DS && kept == [domain.time_dim]  # time series
        series = Vector{SVector{M, T}}(undef, Nt)
        takes = Nt > 0 && _takes_measure(stat, SVector{1, T}(t[1]), u[1], u_ana === nothing ? nothing : u_ana[1], steps[1])
        @batch for n in 1:Nt
            measure = _step_measure(takes, volumes, S, steps, n)
            series[n] = _as_svector(_call_stat(stat, SVector{1, T}(t[n]), u[n], u_ana === nothing ? nothing : u_ana[n],
                                               steps[n], measure), Val(M), T)
        end
        return series
    elseif length(kept) == D  # per-particle field (it integrates out nothing: the measure is 1, with volumes too)
        field = Vector{Vector{SVector{M, T}}}(undef, Nt)
        x = sim_data.x
        i = findfirst(!isempty, x)
        takes = i !== nothing && _takes_measure(stat, zero(SVector{D, T}), (u[i][1],),
                                                u_ana === nothing ? nothing : (u_ana[i][1],), steps[i])
        @batch for n in 1:Nt
            x_n = x[n]
            d_n = steps[n]
            measure = _step_measure(takes, nothing, S, steps, n)
            values = Vector{SVector{M, T}}(undef, length(x_n))
            for p in eachindex(x_n)
                fixed = D > DS ? SVector{D, T}(x_n[p]..., t[n]) : SVector{D, T}(x_n[p]...)
                values[p] = _as_svector(_call_stat(stat, fixed, (u[n][p],), u_ana === nothing ? nothing : (u_ana[n][p],),
                                                   d_n, measure), Val(M), T)
            end
            field[n] = values
        end
        return field
    end
    @debug "Statistic :$S keeps $kept, which is not supported for Lagrangian data; skipping."
    return nothing
end

# ==============================================================================
# --- Pointwise reference caches ---
# ==============================================================================

_as_svector(v::Real, ::Val{M}, ::Type{T}) where {M, T} = SVector{M, T}(ntuple(_ -> T(v), Val(M)))
_as_svector(v, ::Val{M}, ::Type{T}) where {M, T} = SVector{M, T}(v)

"""
    generate_pointwise_nan(data)

`NaN`-filled replica of `data.u`, used as the reference when no reference function is available.
"""
generate_pointwise_nan(data::LSimData{D, DS, M, T}) where {D, DS, M, T} =
    [fill(SVector{M, T}(ntuple(_ -> T(NaN), Val(M))), length(x)) for x in data.x]

generate_pointwise_nan(data::ESimData{D, DS, M, T}) where {D, DS, M, T} =
    fill(SVector{M, T}(ntuple(_ -> T(NaN), Val(M))), size(data.u))

"""
    generate_pointwise_reference(data, ref_func)

Evaluates `ref_func(x)` at the spacetime coordinates `x::SVector{D}` of every grid node or particle
(multithreaded). `ref_func` may return an `SVector`, a tuple/vector or a number.
"""
function generate_pointwise_reference(ldata::LSimData{D, DS, M, T}, ref_func) where {D, DS, M, T}
    Nt = length(ldata.t)
    u_ana = Vector{Vector{SVector{M, T}}}(undef, Nt)
    t = ldata.t
    x = ldata.x
    @batch for n in 1:Nt
        t_n = t[n]
        u_ana[n] = D > DS ? [_as_svector(ref_func(SVector{D, T}(p..., t_n)), Val(M), T) for p in x[n]] :
                            [_as_svector(ref_func(SVector{D, T}(p...)), Val(M), T) for p in x[n]]
    end
    return u_ana
end

function generate_pointwise_reference(edata::ESimData{D, DS, M, T}, ref_func) where {D, DS, M, T}
    u = edata.u
    u_ana = similar(u)
    axes = edata.axes
    @batch for i in eachindex(u)
        I = CartesianIndices(u)[i]
        u_ana[i] = _as_svector(ref_func(SVector{D, T}(ntuple(d -> axes[d][I[d]], Val(D)))), Val(M), T)
    end
    return u_ana
end
