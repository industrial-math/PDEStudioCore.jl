# ==============================================================================
# --- Conversions between Eulerian and Lagrangian representations ---
# ==============================================================================

function _check_res(res::Tuple, D::Int)
    length(res) == D || throw(ArgumentError("expected a spacetime resolution with $D entries, got $res"))
    all(r -> r isa Integer && r >= 1, res) || throw(ArgumentError("resolutions must be positive integers, got $res"))
    return ntuple(d -> Int(res[d]), D)
end

# A value in at least Float64 for arithmetic whose intermediate results can overflow a narrower type (`b - a` of
# Float16 bounds, squares of Float16 values) where the final result doesn't. (Data is always floating point, see
# `DomainInfo`; other numbers, e.g. a reference function's integers, are made floating point.)
_wide(x::AbstractFloat) = convert(promote_type(typeof(x), Float64), x)
_wide(x::Real) = float(x)

_linspace(a::T, b::T, n::Int) where {T} = n == 1 ? T[a] : T.(range(_wide(a), _wide(b), length = n))

# The mean node distance of `n` nodes from `a` to `b` (`one(T)` for a single node), computed wide, converted at the end
_axis_spacing(a, b, n::Integer, ::Type{T}) where {T} = n > 1 ? T((_wide(b) - _wide(a)) / (n - 1)) : one(T)

function _copy_domain(domain::DomainInfo{D, T}; spacing = domain.spacing) where {D, T}
    return DomainInfo{D, T}(domain.dim_keys, domain.mins, domain.maxs, spacing, domain.time_dim, domain.stat_registry)
end

function _nearest_index(t::AbstractVector, tv)
    i = searchsortedfirst(t, tv)
    i <= 1 && return 1
    i > length(t) && return length(t)
    return (tv - t[i - 1]) <= (t[i] - tv) ? i - 1 : i
end

# ------------------------------------------------------------------------------
# Scatter algorithm (Lagrangian -> Eulerian)
# ------------------------------------------------------------------------------

"""
    interpolate_to_grid!(::Val{:scatter}, u_out, w_out, field_outs, ldata, field_vals, steps, s_mins, s_maxs, s_dx, grid_shape)

Internal, multithreaded inverse-distance scatter of the particles (and particle field statistics)
of the native time steps `steps` onto a structured grid. Output slice `k` receives step `steps[k]`.
Cells that receive no particle within the smoothing radius are set to `NaN`; the radius of each slice comes from the
particle count of its own snapshot. The weights are `1 / max(d²/r², 1e-12)`
(`d` the distance, `r` the smoothing radius), accumulated in the element type of `w_out` (at least `Float32`, see
`convert_to_eulerian`), as are positions, spacings and distances: a particle on a grid node dominates it without an
infinite weight, and squared distances don't overflow, also for `Float16` data.
"""
function interpolate_to_grid!(::Val{:scatter}, u_out::AbstractArray, w_out::AbstractArray, field_outs::Tuple,
                              ldata::LSimData{D, DS, M, T}, field_vals::Tuple, steps::AbstractVector{Int},
                              s_mins::SVector{DS, T}, s_maxs::SVector{DS, T}, s_dx::SVector{DS, T},
                              grid_shape::NTuple{DS, Int}) where {D, DS, M, T}
    A = eltype(w_out)   # (the accumulator type: the geometry is computed in it, too; Float16 squares overflow)
    nan_vec = SVector{M, eltype(eltype(u_out))}(ntuple(_ -> NaN, Val(M)))
    mins, dx = SVector{DS, A}(s_mins), SVector{DS, A}(s_dx)
    inv_dx = one(A) ./ dx

    extent = SVector{DS, A}(s_maxs) .- mins
    # Smoothing radius of a snapshot of `np` particles: 1.5x the larger of the grid spacing and the mean particle
    # spacing (the particle counts may differ between snapshots), along the axes with more than one grid node. An axis
    # with one node has no spacing (`s_dx` holds 1 there, the integration measure): it adds no length to the radius
    # and doesn't count as a dimension of the particle spacing.
    spread = SVector{DS, Bool}(ntuple(d -> grid_shape[d] > 1, Val(DS)))
    n_spread = max(1, count(spread))
    function radius2_of(np)
        pts_per_dim = max(1.0, max(1, np)^(1 / n_spread) - 1.0)
        effective = ifelse.(spread, max.(dx, extent ./ A(pts_per_dim)), zero(A))
        return (norm(effective) * A(1.5))^2
    end

    Threads.@threads for k in eachindex(steps)
        n = steps[k]
        x_step = ldata.x[n]
        u_step = ldata.u[n]
        radius2 = radius2_of(length(x_step))
        rad_idx = sqrt(radius2) .* inv_dx
        @inbounds for p in eachindex(x_step)
            pos = SVector{DS, A}(x_step[p])
            all(isfinite, pos) || continue
            idx_float = (pos .- mins) .* inv_dx .+ one(A)
            # Clamp in floating point first, so particles far outside the grid cannot overflow `Int`.
            lo = ntuple(d -> floor(Int, clamp(idx_float[d] - rad_idx[d], one(A), A(grid_shape[d] + 1))), Val(DS))
            hi = ntuple(d -> ceil(Int, clamp(idx_float[d] + rad_idx[d], zero(A), A(grid_shape[d]))), Val(DS))
            for cell in CartesianIndices(ntuple(d -> lo[d]:hi[d], Val(DS)))
                cell_pos = mins .+ dx .* (SVector{DS, A}(Tuple(cell)) .- one(A))
                dist2 = sum(abs2, cell_pos .- pos)
                dist2 <= radius2 || continue
                # (a radius of 0 on a grid of one node: only particles on the node, with the on-node weight)
                w = one(A) / max(radius2 > 0 ? dist2 / radius2 : zero(A), A(1e-12))
                I = D > DS ? CartesianIndex(Tuple(cell)..., k) : cell
                w_out[I] += w
                u_out[I] += u_step[p] * w
                for i in eachindex(field_outs)
                    field_outs[i][I] += field_vals[i][n][p] * w
                end
            end
        end
        # Normalise this time slice (empty cells become NaN).
        @inbounds for cell in CartesianIndices(grid_shape)
            I = D > DS ? CartesianIndex(Tuple(cell)..., k) : cell
            wsum = w_out[I]
            if wsum > 0
                u_out[I] /= wsum
                for i in eachindex(field_outs)
                    field_outs[i][I] /= wsum
                end
            else
                u_out[I] = nan_vec
                for i in eachindex(field_outs)
                    field_outs[i][I] = nan_vec
                end
            end
        end
    end
    return u_out
end

interpolate_to_grid!(::Val{S}, args...) where {S} = throw(ArgumentError("unknown spatial interpolation algorithm :$S"))

"""
    convert_to_eulerian(ldata::LSimData, res::Tuple; spatial_interp = :scatter)

Scatters Lagrangian particles onto a grid with the spacetime resolution `res` (spatial entries,
then the number of time slices). Particle field statistics are scattered as well, time series are
resampled to the output times and other statistics are copied. Output times are evenly spaced
between the first and last recording time; each takes the nearest recorded particle snapshot (the
native times are kept when the number of slices matches).
"""
function convert_to_eulerian(ldata::LSimData{D, DS, M, T}, res::Tuple; spatial_interp::Symbol = :scatter) where {D, DS, M, T}
    res_ = _check_res(res, D)
    domain = ldata.domain
    s_res = ntuple(d -> res_[d], Val(DS))
    s_mins = SVector{DS, T}(ntuple(d -> domain.mins[d], Val(DS)))
    s_maxs = SVector{DS, T}(ntuple(d -> domain.maxs[d], Val(DS)))
    for d in 1:DS
        if s_res[d] > 1 && !(s_maxs[d] > s_mins[d])
            throw(ArgumentError("the particles have no extent along :$(domain.dim_keys[d]); use a resolution of 1 for that dimension"))
        end
    end
    s_dx = SVector{DS, T}(ntuple(d -> _axis_spacing(s_mins[d], s_maxs[d], s_res[d], T), Val(DS)))
    grid_axes = ntuple(d -> _linspace(s_mins[d], s_maxs[d], s_res[d]), Val(DS))

    if D > DS
        nt = res_[D]
        if nt == length(ldata.t)
            steps, t_new = collect(1:nt), copy(ldata.t)
        else
            t_new = _linspace(first(ldata.t), last(ldata.t), nt)
            steps = [_nearest_index(ldata.t, tv) for tv in t_new]
        end
    else
        steps, t_new = [1], T[]
    end
    e_shape = D > DS ? (s_res..., length(steps)) : s_res

    A = promote_type(T, Float64)   # (the scatter accumulates in it: Float16 sums of weights overflow, Float32 products of
                                   # values and on-node weights of up to 1e12 too)
    zero_acc = zero(SVector{M, A})
    u_acc = fill(zero_acc, e_shape)
    w_out = zeros(A, e_shape)

    e_stats = StatDict{M, T}()
    field_keys = Symbol[]
    field_outs = Array{SVector{M, A}, D}[]
    field_vals = Vector{Vector{SVector{M, T}}}[]
    for (key, value) in _raw_stats(ldata)
        key === :Solution && continue
        kept = get_kept_dims(key, domain)
        if length(kept) == D && value isa Vector{Vector{SVector{M, T}}} && _is_particle_field(value, ldata)
            push!(field_keys, key)
            push!(field_outs, fill(zero_acc, e_shape))
            push!(field_vals, value)
        elseif D > DS && kept == [domain.time_dim] && value isa AbstractVector && length(value) == length(ldata.t)
            e_stats[key] = value[steps]
        else
            e_stats[key] = deepcopy(value)
        end
    end

    interpolate_to_grid!(Val(spatial_interp), u_acc, w_out, Tuple(field_outs), ldata, Tuple(field_vals), steps,
                         s_mins, s_maxs, s_dx, s_res)
    u_out = A === T ? u_acc : SVector{M, T}.(u_acc)
    for (i, key) in enumerate(field_keys)
        e_stats[key] = A === T ? field_outs[i] : SVector{M, T}.(field_outs[i])
    end

    if D > DS
        dt = length(t_new) > 1 ? _axis_spacing(first(t_new), last(t_new), length(t_new), T) : domain.spacing[D]
        e_axes = (grid_axes..., t_new)
        e_spacing = SVector{D, T}((s_dx..., dt))
    else
        e_axes = grid_axes
        e_spacing = SVector{D, T}(Tuple(s_dx))
    end
    return ESimData{D, DS, M, T}(ldata.params, _copy_domain(domain; spacing = e_spacing), e_axes, u_out, e_stats,
                                 _derived_metadata(ldata.metadata, :conversion))
end

# ------------------------------------------------------------------------------
# Eulerian resampling
# ------------------------------------------------------------------------------

# Whether two coordinates are equal up to the round-off `tol` of their axis (see `_stencil`)
_same_coordinate(a, b, tol) = abs(_wide(a) - _wide(b)) <= tol

# The stencil of the new coordinate `x` on the old knots `t`: `(i, j, w)` stands for `(1 - w)·v[i] + w·v[j]`, and for
# `v[i]` alone when `i == j`. Linear (`linear = true`) or nearest-neighbour (ties to the later knot), flat outside the
# knots. A coordinate on a knot takes the knot's value alone: a zero weight would still carry a NaN (0·NaN = NaN).
function _stencil(t::AbstractVector, x, linear::Bool)
    n = length(t)
    (n == 1 || x <= first(t)) && return (1, 1, 0.0)
    x >= last(t) && return (n, n, 0.0)
    i = searchsortedlast(t, x)   # t[i] <= x < t[i + 1]
    if !linear
        k = x - t[i] < t[i + 1] - x ? i : i + 1
        return (k, k, 0.0)
    end
    # (a few units in the last place of the axis's largest coordinate: a knot computed as `x0 + i * dx` may be 5.6e-17
    # where the new axis has 0)
    tol = 4 * _wide(eps(max(abs(first(t)), abs(last(t)))))
    _same_coordinate(x, t[i], tol) && return (i, i, 0.0)
    _same_coordinate(x, t[i + 1], tol) && return (i + 1, i + 1, 0.0)
    return (i, i + 1, Float64((_wide(x) - _wide(t[i])) / (_wide(t[i + 1]) - _wide(t[i]))))
end

# Interpolates `vals` along its dimension `d` with the stencils of the new nodes along it.
function _resample_along(vals::AbstractArray, d::Int, stencils::Vector{Tuple{Int, Int, Float64}})
    out = similar(vals, Base.setindex(size(vals), length(stencils), d))
    cart = CartesianIndices(out)
    Threads.@threads for k in eachindex(out)
        I = Tuple(cart[k])
        i, j, w = stencils[I[d]]
        vi = vals[CartesianIndex(Base.setindex(I, i, d))]
        out[k] = i == j ? vi : (1 - w) * vi + w * vals[CartesianIndex(Base.setindex(I, j, d))]
    end
    return out
end

# Interpolates `values` (whose dimensions are the domain dimensions `dims`) from `old_axes` to `new_axes`:
# linear in space, nearest-neighbour (constant) in time, flat extrapolation. One dimension after the other (the
# tensor product of the 1-D interpolations, i.e. multilinear in space): a dimension whose axis doesn't change is
# copied exactly, and a NaN only reaches the new nodes whose interpolation uses it.
function _resample_array(values::AbstractArray, old_axes::Tuple, new_axes::Tuple, domain::DomainInfo, dims::Tuple)
    vals = values
    for d in 1:length(old_axes)
        isequal(old_axes[d], new_axes[d]) && continue
        linear = domain.dim_keys[dims[d]] !== domain.time_dim
        vals = _resample_along(vals, d, [_stencil(old_axes[d], x, linear) for x in new_axes[d]])
    end
    return vals === values ? copy(values) : vals
end

function _resample_stat(key::Symbol, value, data::ESimData, new_axes::Tuple)
    (value isa AbstractArray && !(value isa SVector)) || return deepcopy(value)
    kept = get_kept_indices(key, data.domain)
    (isempty(kept) || ndims(value) != length(kept)) && return deepcopy(value)
    old_axes = ntuple(i -> data.axes[kept[i]], length(kept))
    target = ntuple(i -> new_axes[kept[i]], length(kept))
    if size(value) != map(length, old_axes)
        @warn "Statistic :$key does not match the axes it keeps; copying it unchanged."
        return deepcopy(value)
    end
    all(i -> old_axes[i] == target[i], eachindex(old_axes)) && return deepcopy(value)
    try
        return _resample_array(value, old_axes, target, data.domain, Tuple(kept))
    catch e
        @warn "Could not resample statistic :$key; copying it unchanged." exception = e
        return deepcopy(value)
    end
end

"""
    resample_eulerian(data::ESimData, res::Tuple)

Resamples the solution and all statistics that keep spatial/temporal dimensions to the spacetime
resolution `res`. Space is interpolated linearly, time with nearest-neighbour (constant)
interpolation to avoid cross-fading between snapshots. Resampled axes are uniform and span the old
axes' node range; axes whose resolution does not change are kept as they are (and the values along them). A new
node on an old node takes its value: a `NaN` node only reaches the new nodes whose interpolation uses it.
Returns `data` itself if it already has the requested resolution.
"""
function resample_eulerian(data::ESimData{D, DS, M, T}, res::Tuple) where {D, DS, M, T}
    res_ = _check_res(res, D)
    size(data.u) == res_ && return data
    @info "Resampling Eulerian data from $(size(data.u)) to $res_ (linear in space, nearest in time)..."

    # Axes whose resolution does not change are kept as they are (e.g. adaptive time steps).
    new_axes = ntuple(d -> res_[d] == length(data.axes[d]) ? copy(data.axes[d]) :
                           _linspace(first(data.axes[d]), last(data.axes[d]), res_[d]), Val(D))
    new_u = _resample_array(data.u, data.axes, new_axes, data.domain, ntuple(identity, Val(D)))
    new_stats = StatDict{M, T}()
    for (key, value) in _raw_stats(data)
        key === :Solution && continue
        new_stats[key] = _resample_stat(key, value, data, new_axes)
    end
    new_spacing = SVector{D, T}(ntuple(d -> _axis_spacing(first(new_axes[d]), last(new_axes[d]), res_[d], T), Val(D)))
    return ESimData{D, DS, M, T}(data.params, _copy_domain(data.domain; spacing = new_spacing), new_axes, new_u, new_stats,
                                 _derived_metadata(data.metadata, :conversion))
end

# ------------------------------------------------------------------------------
# Eulerian -> Lagrangian
# ------------------------------------------------------------------------------

"""
    convert_to_lagrangian(data::ESimData)

Turns grid nodes into stationary particles (all time steps share one position vector). Full
fields become per-particle statistics, purely spatial fields are repeated for every time step and
all other statistics are copied.
"""
function convert_to_lagrangian(data::ESimData{D, DS, M, T}) where {D, DS, M, T}
    timed = has_time(data)
    nt = timed ? size(data.u, D) : 1
    t_vec = timed ? copy(data.axes[D]) : T[0]
    s_shape = ntuple(d -> length(data.axes[d]), Val(DS))
    points = vec([SVector{DS, T}(ntuple(d -> data.axes[d][I[d]], Val(DS))) for I in CartesianIndices(s_shape)])
    slice(a, n) = timed ? vec(collect(selectdim(a, D, n))) : vec(collect(a))

    new_x = fill(points, nt)
    new_u = Vector{SVector{M, T}}[slice(data.u, n) for n in 1:nt]

    space_keys = Set(data.domain.dim_keys[1:DS])
    l_domain = _copy_domain(data.domain)
    new_stats = StatDict{M, T}()
    for (key, value) in _raw_stats(data)
        key === :Solution && continue
        kept = get_kept_dims(key, data.domain)
        if value isa AbstractArray{SVector{M, T}} && length(kept) == D && size(value) == size(data.u)
            new_stats[key] = Vector{SVector{M, T}}[slice(value, n) for n in 1:nt]
        elseif timed && value isa AbstractArray{SVector{M, T}} && Set(kept) == space_keys && size(value) == s_shape
            # A purely spatial field becomes a per-particle field at every time step.
            new_stats[key] = fill(vec(collect(value)), nt)
            l_domain.stat_registry[key] = :all
        else
            new_stats[key] = deepcopy(value)
        end
    end
    return LSimData{D, DS, M, T}(data.params, l_domain, t_vec, new_x, new_u, new_stats, _derived_metadata(data.metadata, :conversion))
end
