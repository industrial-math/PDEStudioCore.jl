# ==============================================================================
# --- Data health checks, listing, deletion & import ---
# ==============================================================================

function _aggregate_component(iterator)
    min_v, max_v = Inf, -Inf
    sum_v = 0.0
    valid_count, nan_count = 0, 0
    for val in iterator
        if isnan(val)
            nan_count += 1
        else
            min_v = min(min_v, val)
            max_v = max(max_v, val)
            sum_v += val
            valid_count += 1
        end
    end
    valid_count == 0 && return (NaN, NaN, NaN, Float64(nan_count))
    return (Float64(min_v), Float64(max_v), Float64(sum_v / valid_count), Float64(nan_count))   # (Float64 columns, also for BigFloat data)
end

_component_summary(values, M::Int) =
    reduce(vcat, [collect(_aggregate_component(v[c] for v in values)) for c in 1:M])

function _health_frame(times::AbstractVector, rows::Vector{Vector{Float64}}, M::Int)
    columns = Pair{Symbol, Vector{Float64}}[:Time => Float64.(collect(times))]
    names = [Symbol("C$(c)_$(s)") for c in 1:M for s in ("Min", "Max", "Mean", "NaNs")]
    for (j, name) in enumerate(names)
        push!(columns, name => Float64[row[j] for row in rows])
    end
    return DataFrame(columns...)
end

"""
    check_data(data::ESimData; per_step = false)
    check_data(data::LSimData)

Summarises the numerical health of a dataset as a `DataFrame` with the columns `Time`, then
`C<c>_Min`, `C<c>_Max`, `C<c>_Mean`, `C<c>_NaNs` for every component `c`. Eulerian data is
aggregated into a single row (`Time = NaN`) unless `per_step = true`; Lagrangian data gets one row
per time step.
"""
function check_data(data::ESimData{D, DS, M, T}; per_step::Bool = false) where {D, DS, M, T}
    if per_step && has_time(data)
        rows = [_component_summary(selectdim(data.u, D, n), M) for n in 1:size(data.u, D)]
        return _health_frame(data.axes[D], rows, M)
    end
    return _health_frame([NaN], [_component_summary(data.u, M)], M)
end

function check_data(data::LSimData{D, DS, M, T}) where {D, DS, M, T}
    rows = Vector{Float64}[_component_summary(step, M) for step in data.u]
    return _health_frame(data.t, rows, M)
end

# Parameters stored in a data file (the lightweight "params" entry), or `nothing` if they cannot be read.
function _file_params(path::AbstractString)
    try
        return jldopen(f -> haskey(f, "params") ? f["params"] : nothing, path, "r")
    catch e
        @warn "Could not read the parameters of $(basename(path))" exception = e
        return nothing
    end
end

# `path => params` of every run in the store (most recently written first) whose stored parameters contain all pairs of
# `match_params` (keys may be strings or symbols; values are normalised like stored parameters and compared like the
# hash compares them: `1` is not `true` or `1.0`). Only files at their name count (`<hash>.jld2` of the parameters they
# hold): the files lookups use (see `tidy_sim_data` for the others).
function _files_with_params(match_params::AbstractDict)
    matched = Pair{String, Any}[]
    for path in sort!(_data_files(), by = p -> (mtime(p), basename(p)), rev = true)
        h = _filename_hash(basename(path))
        (h === nothing || islink(path)) && continue   # (the store keeps no links)
        file_params = _store_params(path)   # (a file of another format: not part of the store)
        clean = file_params === nothing ? nothing : _valid_stored(file_params)   # (parameters this version doesn't accept: neither)
        clean !== nothing && calculate_hash(clean) == h || continue
        _has_pairs(clean, match_params) || continue
        push!(matched, path => file_params)
    end
    return matched
end

_param_summary(params, skip) = join(("$k = $(val2str(v))" for (k, v) in sort(collect(params), by = p -> string(first(p)))
                                     if !(Symbol(k) in skip)), ", ")

"""
    find_sim_data(match_params = Dict(); io = stdout, verbose = true)

Lists the data files of the runs whose stored parameters contain all the given key-value pairs, i.e. any subset of a
run's parameters (keys may be strings or symbols; an empty filter lists every run). Values are compared as the hash
tells them apart: `1` matches neither `true` nor `1.0`. Only the lightweight `params` metadata is read. Prints one line per file (most recently written first) with the parameters that were not part of
the filter, and returns the file paths. Files that aren't part of the store (see [`tidy_sim_data`](@ref)) aren't listed.

```julia-repl
julia> find_sim_data(Dict("N" => 100));
2 data files with N = 100:
  3f9a51c0….jld2   cfl = 0.5, scheme = upwind, sim_func_name = :advection_solver_1d
  b02c7e14….jld2   cfl = 0.5, scheme = lax_friedrichs, sim_func_name = :advection_solver_1d
```
"""
function find_sim_data(match_params::AbstractDict = Dict{Symbol, Any}(); io::IO = stdout, verbose::Bool = true)
    matched = _files_with_params(match_params)
    paths = String[first(m) for m in matched]
    verbose || return paths
    n = length(paths)
    filter_str = isempty(match_params) ? "" : " with " * _param_summary(match_params, Set{Symbol}())
    println(io, n, " data file", n == 1 ? "" : "s", filter_str, n == 0 ? "." : ":")
    skip = Set(Symbol(k) for k in keys(match_params))
    for (path, params) in matched
        extra = _param_summary(params, skip)
        println(io, "  ", basename(path), isempty(extra) ? "" : "   " * extra)
    end
    return paths
end

"""
    delete_sim_data(match_params::AbstractDict; dry_run = false)

Deletes every data file whose stored parameters contain all the given key-value pairs (the files
[`find_sim_data`](@ref) lists). Returns the paths of the (would-be) deleted files.
An empty filter is rejected because it would match every file.

```julia-repl
julia> delete_sim_data(Dict(:N => 100, :scheme => "upwind"))
```
"""
function delete_sim_data(match_params::AbstractDict; dry_run::Bool = false)
    isempty(match_params) && throw(ArgumentError("refusing to delete with an empty filter (it would match every file)"))
    matched = String[]
    for (path, _) in _files_with_params(match_params)
        push!(matched, path)
        if dry_run
            @info "Would delete $(basename(path))"
        else
            @warn "Deleting file matching criteria: $(basename(path))"
            rm(path)
        end
    end
    return matched
end

"""
    import_sim_data(source; filter_pairs = nothing, remove_keys = Symbol[], postprocessing = true) -> Vector{Pair{String, String}}

Copies runs into the store, the data folder of the current save path: the `.jld2` file `source`, or every `.jld2`
file below the directory `source` (e.g. the data folder of another save path or of another machine). Each run is stored under the hash of its parameters, as `data/<hash>.jld2` ([`calculate_hash`](@ref)).
The source must lie outside the data folder (and not contain it); it is only read.

Each selected source file is copied next to its destination, and that copy is checked before it is renamed into
place: it must hold a dataset (`"raw"`) whose parameters, kind and shape are those stored in the file, in this version's
file format (4, PDEStudioCore 0.10 and later: there is no compatibility with earlier formats; convert such data first,
or recompute it, see "Data of earlier versions" in the manual). Files that fail (can't be read, no dataset, another
file format, …) are reported and skipped. Every copy is written atomically, so an interrupted import is simply run again.

A run that is stored already is skipped. Nothing at a destination is ever replaced: a stored file of the parameters
that isn't a usable run (e.g. without its dataset), a file of other parameters or one whose parameters can't be read,
a file of another format, and a symbolic link are reported (move or delete them, then import again). Of several source files of the same parameters the
first (by path) is imported, the others are reported.

# Keywords
- `filter_pairs`: only import runs whose stored parameters contain these exact pairs (compared as the hash tells
  values apart: `1` matches neither `true` nor `1.0`).
- `remove_keys`: parameter keys that didn't affect the result (e.g. one that no longer exists), dropped from the
  parameters. Otherwise the run is copied as it is: its data, statistics, and evaluation and post-processing records.
  To change a parameter that matters, run the solver again.
- `postprocessing = false`: the copies leave out the post-processing layer: the statistics that post-processors added
  and their records (the simulation and reference layers are copied as they are). For a study that post-processes
  copies of another store's runs with its own post-processor: another post-processor's statistics don't take names
  it needs, and its records don't count. The source files are never changed.

Returns the `source => destination` pairs of the runs it copied.
"""
function import_sim_data(source::AbstractString; filter_pairs = nothing, remove_keys::AbstractVector = Symbol[],
                         postprocessing::Bool = true)
    dir = _data_dir()
    real(p) = ispath(p) ? realpath(p) : abspath(p)
    inside(a, b) = startswith(joinpath(real(a), ""), joinpath(real(b), ""))
    (inside(source, dir) || inside(dir, source)) && throw(ArgumentError(
        "import_sim_data: $source and the data folder $dir overlap; import from a folder outside of it (to change " *
        "parameters of stored runs, move the files out of the data folder first)"))
    paths = if isfile(source)
        [String(source)]
    elseif isdir(source)
        sort!([joinpath(root, f) for (root, _, files) in walkdir(source) for f in files if endswith(f, ".jld2")])
    else
        throw(ArgumentError("import_sim_data: $source is neither a file nor a directory"))
    end
    remove = Set(Symbol.(remove_keys))
    filter_pairs === nothing || (filter_pairs = collect(filter_pairs))   # (read for every file: a one-pass iterator once)
    imported, skipped, failed = Pair{String, String}[], String[], String[]
    duplicates = String[]   # (sources with the parameters of an earlier source of this call)
    sources = Dict{String, String}()   # destination => the source imported to it here
    for src in paths
        # (the filter on the lightweight parameters: the dataset of a run it excludes isn't loaded)
        stored = try jldopen(f -> haskey(f, "params") ? f["params"] : nothing, src, "r") catch; nothing end
        if !(stored isa AbstractDict)
            @warn "Not imported: $src: " * something(_run_problem(src), "it has no parameters")
            push!(failed, src); continue
        end
        old = _valid_stored(stored)
        if old === nothing
            @warn "Not imported: $src: its parameters aren't valid parameters of this version (see \"What identifies a " *
                  "parameter value\" in the manual)"
            push!(failed, src); continue
        end
        filter_pairs === nothing || _has_pairs(old, filter_pairs) || continue
        params = _normalize_params(filter(p -> !(first(p) in remove), old))
        dest = _hash_path(calculate_hash(params), dir)
        if haskey(sources, dest)
            @warn "Not imported: $src holds the parameters of $(sources[dest]), imported before"
            push!(duplicates, src); continue
        end
        state = _file_state(dest, params)
        if state in (:other, :unreadable, :format)
            @warn "Not imported: $src. " * sprint(showerror, _name_taken(dest, state))
            push!(failed, src); continue
        end
        if state === :same   # (never replaced: only `delete_sim_data` deletes)
            problem = _run_problem(dest)
            if problem === nothing
                @info "Already stored: $src (as $(basename(dest)))"
                push!(skipped, src)
            else
                @warn "Not imported: $src. $dest holds these parameters, but isn't a usable run ($problem); move or " *
                      "delete it, then import again."
                push!(failed, src)
            end
            continue
        end
        staged = _tmp_path(dest)
        try
            mkpath(dir)
            cp(src, staged; follow_symlinks = true)   # (what is checked is what is installed)
            checked = _run_problem(staged)
            checked === nothing && _raw_identity(_file_params(staged)) != _raw_identity(stored) &&
                (checked = "it changed while it was imported")
            if checked !== nothing
                @warn "Not imported: $src: $checked"
                push!(failed, src); continue
            end
            # (the post-processing layer is left out: only if there is one, the copy is written again)
            drop_post = !postprocessing && haskey(_open_data(_file_metadata, staged), :postprocessed)
            if _raw_identity(stored) == _identity(params) && !drop_post
                mv(staged, dest; force = true)   # (stored as it is: the checked copy)
            else   # (keys removed, or no post-processing: the same data and records, stored with the remaining parameters)
                raw = _open_data(f -> (r = f["raw"]; r.metadata = _file_metadata(f); r), staged)
                if drop_post
                    foreach(k -> delete!(_raw_stats(raw), k), _post_keys(_post_records(raw.metadata)))
                    delete!(raw.metadata, :postprocessed)
                end
                empty!(raw.params)
                merge!(raw.params, params)
                # (the records belong to the run under its new parameters: the removed keys didn't change its results)
                if haskey(raw.metadata, :stat_records)
                    r = _stat_records(raw.metadata)
                    r[:params] = calculate_hash(params)
                    raw.metadata[:stat_records] = r
                end
                _write_sim_file(dest, raw, Dict{String, Any}(), staged)   # (the records are in the metadata)
            end
        catch e
            e isa InterruptException && rethrow()
            @warn "Not imported: $src" exception = e
            push!(failed, src); continue
        finally
            ispath(staged) && rm(staged; force = true)   # (`rm` throws if the data folder isn't a directory)
        end
        sources[dest] = src
        push!(imported, src => dest)
    end
    @info "Imported $(length(imported)) run(s) into $dir" *
          (isempty(skipped) ? "" : "; $(length(skipped)) skipped (stored already)") *
          (isempty(duplicates) ? "" : "; $(length(duplicates)) duplicate source(s) (the parameters of an earlier source)") *
          (isempty(failed) ? "" : "; $(length(failed)) file(s) not imported (see above)")
    return imported
end

# Why the file at `path` isn't a usable run (a text), or `nothing`: it must be in the current file format, with the
# fast metadata, and hold a dataset as "raw" whose parameters, kind and shape are the ones stored next to it. Loads the
# dataset.
function _run_problem(path::AbstractString)
    try
        return jldopen(path, "r") do f
            (v = _format_version(f)) == _FORMAT_VERSION || return "it was written by " *
                (v > _FORMAT_VERSION ? "a later" : "an earlier") * " version of PDEStudioCore (file format $v; this version " *
                "imports format $_FORMAT_VERSION only: recompute it, or convert it first)"
            all(k -> haskey(f, k), ("raw", "native", "shape", "params")) || return "it has no dataset or no fast metadata"
            raw, stored = f["raw"], f["params"]
            raw isa AbstractSimData || return "its \"raw\" entry is no dataset (a $(typeof(raw)))"
            a, b = _valid_stored(raw.params), _valid_stored(stored)
            (a === nothing || b === nothing) && return "its parameters aren't valid parameters of this version"
            _identity(a) == _identity(b) || return "its dataset has other parameters than the file"
            (f["native"] === _data_kind(raw) && Tuple(f["shape"]) == _data_shape(raw)) ||
                return "the kind or shape stored in it isn't that of its dataset"
            return nothing
        end
    catch e
        e isa InterruptException && rethrow()
        return "it can't be read ($(sprint(showerror, e)))"
    end
end


"""
    tidy_sim_data(; dry_run = false, min_tmp_age = 3600) -> (temp_files, foreign)

Removes the temporary files of writes that never finished (a process killed while writing) from the data folder, if
they are older than `min_tmp_age` seconds (a running write keeps its temporary file younger), and lists the files
there that aren't part of the store: `.jld2` files under other names than `<hash>.jld2` (e.g. data of earlier
versions or copies), files whose stored parameters have another hash than their name, files whose parameters can't
be read or aren't valid parameters of this version, and symbolic links (the store keeps none). Lookups never use them, and they are never deleted here: move them
out of the data folder and bring their runs into the store with [`import_sim_data`](@ref).

Returns the paths of the temporary files it removed (with `dry_run = true`: would remove) and of the foreign files.
"""
function tidy_sim_data(; dry_run::Bool = false, min_tmp_age::Real = 3600)
    dir = _data_dir()
    temp_files, foreign = String[], String[]
    isdir(dir) || return (temp_files = temp_files, foreign = foreign)
    for path in _data_files(dir)
        h = _filename_hash(basename(path))
        p = h === nothing || islink(path) ? nothing : _store_params(path)
        clean = p === nothing ? nothing : _valid_stored(p)
        clean !== nothing && calculate_hash(clean) == h || push!(foreign, path)
    end
    now_s = time()
    for f in readdir(dir)
        occursin(r"\.jld2\.\d+_[0-9a-f]+_\d+\.tmp$", f) || continue
        path = joinpath(dir, f)
        now_s - mtime(path) >= min_tmp_age && push!(temp_files, path)
    end
    if !dry_run
        foreach(path -> rm(path; force = true), temp_files)
        isempty(temp_files) || @info "Removed $(length(temp_files)) temporary file(s)."
    end
    isempty(foreign) || @info "$(length(foreign)) file(s) in $dir aren't part of the store (lookups don't use them): " *
                              join(basename.(foreign), ", ")
    return (temp_files = temp_files, foreign = foreign)
end

"""
    sim_data_table(match_params = Dict()) -> DataFrame

One row per stored run whose parameters contain all pairs of `match_params` (as [`find_sim_data`](@ref)), most
recently written first: `file`, `created` (when the data was made, from its provenance), `size_mb`, `kind` (`:eulerian` / `:lagrangian`), `shape`,
`format_version`, `stats` (the available statistics), `postprocessed` (the names of the post-processors that ran, or `missing`),
`wall_time` (seconds the solver took, if recorded), `solver`, then one column per parameter (`missing` where a
run doesn't have it; a parameter named like one of the columns before gets the column `param_<name>`, with more
`param_` prefixes if that is a parameter, too). Only the lightweight entries of each file are read.
"""
function sim_data_table(match_params::AbstractDict = Dict{Symbol, Any}())
    rows = Dict{Symbol, Any}[]
    fixed = [:file, :created, :size_mb, :kind, :shape, :format_version, :stats, :postprocessed, :wall_time, :solver]
    files = collect(_files_with_params(match_params))
    # (a parameter `solver`: column `param_solver`, or `param_param_solver` if a file has a parameter `param_solver`; the
    # names are chosen once for all files, so a column means the same parameter in every row)
    names = Set{Symbol}(Symbol(k) for (_, params) in files for k in keys(params))
    column = Dict{Symbol, Symbol}()
    for key in sort!(collect(names), by = string)
        col = key
        while col in fixed || (col != key && col in names)
            col = Symbol("param_", col)
        end
        column[key] = col
    end
    for (path, params) in files
        row = Dict{Symbol, Any}(:file => basename(path), :size_mb => round(filesize(path) / 2^20, digits = 3))
        row[:created] = missing
        try
            jldopen(path, "r") do f
                row[:kind] = haskey(f, "native") ? f["native"] : missing
                row[:shape] = haskey(f, "shape") ? Tuple(f["shape"]) : missing
                row[:format_version] = _format_version(f)
                row[:stats] = haskey(f, "stat_keys") ? sort!(collect(Symbol, f["stat_keys"])) : missing
                md = _file_metadata(f)
                post = get(md, :postprocessed, nothing)
                row[:postprocessed] = post isa AbstractDict && !isempty(post) ?
                                      join(sort!(string.(collect(keys(post)))), ", ") : missing
                prov = get(md, :provenance, nothing)
                row[:wall_time] = prov isa AbstractDict ? get(prov, :wall_time, missing) : missing
                created = prov isa AbstractDict ? get(prov, :created, nothing) : nothing
                row[:created] = created isa AbstractString ? something(tryparse(DateTime, created), missing) : missing
                row[:solver] = prov isa AbstractDict ? get(prov, :solver, missing) : missing
            end
        catch e   # (a file that can't be read leaves its columns `missing`, the table goes on)
            e isa InterruptException && rethrow()
            @warn "Could not read the metadata of $(basename(path))" exception = e
        end
        for (k, v) in params
            row[column[Symbol(k)]] = v
        end
        push!(rows, row)
    end
    pkeys = sort!(collect(setdiff(union(Set{Symbol}(), (keys(r) for r in rows)...), fixed)), by = string)
    cols = [fixed; pkeys]
    return DataFrame([c => Any[get(r, c, missing) for r in rows] for c in cols])
end

# --- A configuration from stored runs ---------------------------------------------------------------------------

# Method names `config_from_files` refuses besides those of reference methods: PDEStudio's CSV scopes (a method of
# that name isn't saved in a state CSV) and the name under which a studio shows the run of a configuration without
# methods
const _RESERVED_METHOD_NAMES = ("Shared", "Sweep", "Config", "default")

# The canonical encoding of one normalised parameter value (part of what the hash digests): values are the same
# parameter exactly when their encodings are equal (`true` is not `1`, `1` is not `1.0`)
_value_identity(v) = (io = IOBuffer(); _encode(io, v); String(take!(io)))

# The stored parameters of `path` and the hash its name stands for, after checking that it is a run of the store
# (in the data folder of the save path, at its own name, in this version's format); else an `ArgumentError` that
# says what to do
function _stored_run(path::AbstractString, data_dir::AbstractString)
    file = abspath(path)
    name = basename(file)
    ispath(file) || islink(file) || throw(ArgumentError("config_from_files: $path doesn't exist"))
    islink(file) && throw(ArgumentError("config_from_files: $path is a symbolic link; the store keeps no links " *
                                        "(give the file it points to, inside the data folder of the save path)"))
    isdir(file) && throw(ArgumentError("config_from_files: $path is a folder; give its run files, e.g. " *
                                       "`find_sim_data(; verbose = false)` for every run in the store"))
    if !isdir(data_dir) || realpath(dirname(file)) != realpath(data_dir)
        hint = basename(dirname(file)) == "data" ?
               "set the save path to its store first (`set_save_path!($(repr(dirname(dirname(file)))))`), or " : ""
        throw(ArgumentError("config_from_files: $path isn't in the data folder of the save path ($data_dir); " *
                            hint * "copy the run into the store with `import_sim_data`"))
    end
    h = _filename_hash(name)
    h === nothing && throw(ArgumentError("config_from_files: $path isn't named like a run of the store " *
                                         "(`<hash>.jld2`); bring it in with `import_sim_data` (see `tidy_sim_data`)"))
    v = try _file_format(file) catch; nothing end
    v isa Integer && v != _FORMAT_VERSION &&
        throw(ArgumentError("config_from_files: $path is a file of another format (file format $v; this version " *
                            "reads $_FORMAT_VERSION), which isn't part of the store; see \"Data of earlier versions\""))
    stored = _store_params(file)
    stored === nothing && throw(ArgumentError("config_from_files: the parameters of $path can't be read"))
    clean = _valid_stored(stored)
    clean === nothing && throw(ArgumentError("config_from_files: the parameters stored in $path aren't valid " *
                                             "parameters of this version"))
    calculate_hash(clean) == h ||
        throw(ArgumentError("config_from_files: the parameters stored in $path have another hash than its name, so " *
                            "it isn't a run of the store; bring it in with `import_sim_data` (see `tidy_sim_data`)"))
    return clean, h
end

function _method_labels(labels, n::Int)
    labels === nothing && return Symbol[Symbol("run_", i) for i in 1:n]
    labels isa Union{AbstractString, Symbol} && (labels = [labels])
    length(labels) == n ||
        throw(ArgumentError("config_from_files: $(length(labels)) labels for $n files; give one label per file"))
    names = Symbol[]
    for l in labels
        l isa Union{AbstractString, Symbol} ||
            throw(ArgumentError("config_from_files: the label $(repr(l)) is neither a String nor a Symbol"))
        s = Symbol(l)
        isempty(strip(String(s))) && throw(ArgumentError("config_from_files: a label is empty"))
        s in names && throw(ArgumentError("config_from_files: the label :$s is given twice; each file needs its own"))
        is_reference_method(s) &&
            throw(ArgumentError("config_from_files: the label :$s marks a reference method (see `is_reference_method`), " *
                                "which the pipeline and the studio skip; choose another"))
        String(s) in _RESERVED_METHOD_NAMES &&
            throw(ArgumentError("config_from_files: the label :$s is reserved (the names " *
                                join(_RESERVED_METHOD_NAMES, ", ") * " are not method names); choose another"))
        push!(names, s)
    end
    return names
end

"""
    config_from_files(files; labels = nothing) -> SimulationConfig
    config_from_files(file::AbstractString; labels = nothing) -> SimulationConfig

Builds **one** [`SimulationConfig`](@ref) from runs in the store, one method per file, from the parameters stored in
the files: to look at stored runs (e.g. in PDEStudio) without the code or configuration that made them. Only the
lightweight `"params"` entry of each file is read; nothing is written, moved or copied, and neither the solver nor the
types of the parameters need to be loaded (a value of a custom type is stored as its text, which is the same
parameter, see "Parameter Normalisation" in the manual).

- `files`: paths of run files in the data folder of the current save path (`<save path>/data/<hash>.jld2`), e.g.
  from [`find_sim_data`](@ref). Each must be a run of the store: at its own name (the hash of the parameters it
  holds), in this version's file format, not a symbolic link, and each run only once. Files elsewhere are refused:
  set the save path to their store (`set_save_path!`) or copy them in with [`import_sim_data`](@ref).
- `labels`: one method name per file (`String`s or `Symbol`s), in the order of `files`; default `run_1`, `run_2`, … .
  Refused: duplicates, names of reference methods ([`is_reference_method`](@ref): these are never run or shown), and
  `Shared`, `Sweep`, `Config` and `default`.

The parameters that all files have, with the same value (as the hash compares values: `true` is not `1`, `1` is not
`1.0`), become `shared`; the others become the parameters of each file's method, also a key some files lack or that
differs between them. So a parameter that differs between the runs (e.g. a resolution) becomes a method parameter, not
a swept one: the configuration has no `varied` parameters, and the runs are told apart by their method names. The
methods run in the order of `files` (`defaults`). One file without a label gives a configuration without methods
(`shared` only); with a label, one method of that name.

Every run of the result is exactly one file's stored parameters, so [`generate_tasks`](@ref) gives the files' runs
(`calculate_hash` of each task is the name of its file); this is checked before the configuration is returned. Its
`reference` and `postprocess` are `nothing` and it has no `sources`.

The configuration describes stored runs: use it with computing off (`run_all_simulations(config; dry_run = true)`,
PDEStudio's `compute = false`). Running it would call the solver named by the stored `:sim_func_name` with the stored
parameters, values of custom types as text.

Throws an `ArgumentError` naming the file and what to do for anything it refuses.

```julia
set_save_path!("results")
files = find_sim_data(Dict(:sim_func_name => :cad_solver); verbose = false)
config = config_from_files(files; labels = ["cons", "ghost", "gas"])
```
"""
config_from_files(file::AbstractString; labels = nothing) = config_from_files([file]; labels)

function config_from_files(files::AbstractVector; labels = nothing)
    isempty(files) && throw(ArgumentError("config_from_files: no files given"))
    all(f -> f isa AbstractString, files) ||
        throw(ArgumentError("config_from_files: give the files as paths (strings)"))
    names = labels === nothing && length(files) == 1 ? Symbol[] : _method_labels(labels, length(files))
    data_dir = _data_dir()
    runs = ParamDict[]
    hashes = String[]
    for (i, f) in enumerate(files)
        clean, h = _stored_run(f, data_dir)
        j = findfirst(==(h), hashes)
        j === nothing || throw(ArgumentError("config_from_files: $(files[j]) and $f are the same run; give each run once"))
        push!(runs, clean)
        push!(hashes, h)
    end

    # shared: the pairs every file has with the same value (by its encoding); methods: the rest of each file
    first_run = runs[1]
    ids = Dict{Symbol, String}(k => _value_identity(v) for (k, v) in first_run)
    shared = ParamDict(k => v for (k, v) in first_run
                       if all(r -> haskey(r, k) && _value_identity(r[k]) == ids[k], @view runs[2:end]))
    methods = MethodDict(m => ParamDict(k => v for (k, v) in r if !haskey(shared, k)) for (m, r) in zip(names, runs))
    config = SimulationConfig(shared, methods, copy(names))

    # each run of the configuration is its file (e.g. a stored parameter `:ignore` would be read as the method's
    # list of shared keys to leave out)
    for (i, h) in enumerate(hashes)
        task = isempty(names) ? copy(shared) : assemble_params(shared, methods, names[i])
        calculate_hash(task) == h ||
            throw(ArgumentError("config_from_files: the parameters of $(files[i]) can't be given as a method of a " *
                                "configuration (is one of them named `:ignore`?)"))
    end
    return config
end
