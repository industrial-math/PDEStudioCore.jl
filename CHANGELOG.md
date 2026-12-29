# Changelog

All notable changes to PDEStudioCore.jl are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the package uses [semantic versioning](https://semver.org/); before 1.0, a minor release may break. Numbers in parentheses are pull requests on GitHub (`industrial-math/PDEStudioCore.jl`). PDEStudioCore is the headless backend of [PDEStudio.jl](https://github.com/industrial-math/PDEStudio.jl) and [HyperCloud.jl](https://github.com/industrial-math/HyperCloud.jl); entries say what code built on it would notice: the cache hash (`_HASH_FORMAT`), the file format of the store (`_FORMAT_VERSION`), the statistics layers and the API.

## [Unreleased]

### Fixed

- A stored run that records a solver version (a solver from a package) no longer logs "Could not resolve function …"
  each time the pipeline checks it for changed code while the solver can't be looked up (e.g. another target module):
  the version just isn't compared, as before. A run that needs the solver still warns and fails with the reason.

## 0.12.5 - 2026-12-25

### Added

- **`cache_enabled()`** returns whether conversions are cached in the data files (the switch of `enable_cache!`), and
  **`set_save_path!(path; create = false)`** points the store at a folder for the current process without creating
  `data/` and `figures/` (the default `create = true` is the behaviour so far). `get_save_path()` is documented as a
  pure getter. PDEStudio's figure renderer used the internals `_ENABLE_CONV_CACHE` and `_SAVE_ROOT_PATH` for this;
  nothing else changes.

## 0.12.4 - 2026-12-25

### Added

- **`config_from_files(files; labels = nothing)`** builds one `SimulationConfig` from runs in the store, one method
  per file (labels given, else `run_1`, `run_2`, …), from the parameters stored in the files: stored runs can be
  opened (e.g. in PDEStudio, with computing off) without the solver, the parameter types or the configuration that
  made them. Shared are the pairs all files have with the same value as the hash compares them (`true` is not `1`);
  everything else, also a parameter that differs between the runs, becomes a method parameter. Only the `"params"`
  entry is read and nothing is written; files outside the data folder of the save path, under other names than their
  hash, of another format, links, a run given twice and reference-like or reserved labels are refused with an
  `ArgumentError` that says what to do. Each task of the result is checked to hash to its file's name. The hash, the
  parameter normalisation and the file format are unchanged.

## 0.12.3 - 2026-12-09

### Changed

- **Statistics of particle data use a per-step measure** (#92). The particles of a time step share the volume of the
  domain equally: a statistic at step `n` integrates with `V / N_n`, where `N_n` counts the step's particles with
  finite positions and `V` is the volume of the box given by `xmins`/`xmaxs` or, without bounds, of the bounding box
  of the first time step. Before, every step used the box over all steps and the largest particle count, so identical
  initial particles got different masses depending on where they moved later. In the `test_particles_2d` example
  (explicit Euler), the mass at `t = 0` for `dt = 0.05 / 0.02 / 0.01` was 264 / 29.8 / 14.2 and is now 3.388 for all
  three; with RK4 (rigid rotation) the mass is constant over time. Data whose particle count doesn't change and
  that stays in its initial box, data with bound overrides, and particle data converted from grids give the same
  statistics as before. A first step without volume (one particle, all on a line) falls back to the box of all
  steps. Statistics that keep no dimension use the measure of the step with the most particles. `DomainInfo`, the
  file format and the hash are unchanged.
- **Particle statistics integrate with the solver's volumes** (#93). `calc_stat` methods may take the keyword
  `measure`: the integration measure of the values in `u`, a number (grids, particle data without volumes) or one
  weight per value (particle data with volumes), so `sum(f.(u) .* measure)` is right for both. Methods without the
  keyword are called as before. Lagrangian data with a statistic `:volumes` that keeps all dimensions (one value per
  particle and step, as HyperCloud stores it) is integrated with those volumes; statistics that keep no dimension get
  each volume times the time spacing. Without usable volumes (not all dimensions kept, a registered statistic, or a
  non-finite or negative value at a particle with a finite position) the dataset uses the uniform measure of #92,
  with one warning per statistics pass in the latter cases. The presets take the keyword; for grids and particle data
  without volumes their results are bit-identical (0 differences over 334 statistics of 42 random datasets). On five
  stored 1-D BGK runs with adaptivity the mass drift over the run was 5e-8 to 3e-4 with the stored volumes, against
  2.6 % to 4.0 % with the measure of #92 and 1.7 % to 2.4 % before #92. Cost on 10^5 particles × 20 steps with a
  reference: 0.72 s before, 0.84 s with volumes. With volumes, `xmins`/`xmaxs` no longer matter for the statistics,
  and a particle with a non-finite position weighs 0.
- Stored statistics of particle data keep their old measure until they are evaluated again
  (`run_all_simulations(config; calculate_stats = true, force_stats = true)`). Statistics are also not evaluated
  again when `:volumes` is edited by hand after the run (documented).
- `resample_eulerian` resamples one axis at a time with 1-D stencils (#88): an axis whose resolution is kept is an
  exact copy, and a new node on an old node takes its value, so a NaN node no longer spreads to valid nodes. Without
  NaN the results equal the old ones to 1 eps.
- `convert_to_eulerian` takes the smoothing radius of each time slice from that slice's particle count (before: the
  first snapshot's, so later slices were smeared when particles were added), and an axis with resolution 1 adds no
  length to the radius. When every spatial axis has resolution 1 the radius is 0 (before, the node averaged everything
  within 1.5 length units). Conversions cached by the old code (`enable_cache!(true)`) are served until the run is
  saved again or deleted (#88).
- **Stricter input:** parameter values that were stored as text are refused with an `ArgumentError` naming the
  parameter and how to write it (#91): containers whose element or value type `str2val` can't read
  (`split("He,Ar", ",")`, `[1:2, 3:5]`, `[(1.0,), (1.0, 2.0)]`), `Pair`s (write a tuple or a `Dict`), and types as
  values that `str2val` can't read back (`Vector{<:Real}`, `Tuple{Vararg{Int64}}`). Accepted values keep their
  normalisation and hashes (0 differences over a generated corpus of 4000 nested values); stored runs with such a
  value keep their text parameter. Package and session types are still stored by name. Files of values still read
  and write pair literals.
- Further refusals of inputs that gave wrong or order-dependent results (#88): NaN/Inf in axes and times
  (`create_sim_data`), coordinate arrays that aren't an ndgrid tensor grid, a `String` and a `Symbol` key of the same
  name in parameters, methods or varied dicts, and a `bundle_sources` plan in which a copy would overwrite another
  file of the bundle.
- Repository, documentation and badge links point to the renamed organisation `industrial-math` and to
  `www.industrial-mathematics.org` (#84).

### Fixed

- A solver result made by a conversion is stored as the task's native run, not as a derived dataset whose statistics
  could never be saved (#88).
- A solver that adds a non-data value (a closure, an `Int32`) to its parameter copy no longer loses its result; it is
  stored under the task's parameters with a warning (#88).
- Store filters (`find_sim_data`, `sim_data_table`, `delete_sim_data`, `import_sim_data(...; filter_pairs)`) accept a
  top-level `nothing` (#88).
- `generate_tasks` warns about a misspelled part of a `joint_sweep`, as for ordinary varied keys (#88).
- `import_sim_data`'s summary counts duplicate sources apart from runs already stored (#88).
- `param_literal` keeps `Float32`/`Float16` and static-vector element types in untyped matrices and higher-dimensional
  arrays, and writes type names without module paths, so `str2val` reads them in any session (#88).

### Removed

- The dependency Interpolations.jl (#91).

## 0.12.2 - 2026-11-30

### Added

- `import_sim_data(source; postprocessing = false)` copies runs without the post-processing layer (the statistics
  post-processors added and their records), so a study can post-process copied runs with its own post-processor and
  statistic names (#83). Simulation and reference layers are copied as they are, runs without such a layer byte for
  byte, and the default (`true`) is unchanged.

### Changed

- The warning about an outdated reference layer, the `run_all_simulations` docstring and the data guide say that
  `force_stats = true` re-evaluates the statistics without running the simulations again (#83).

## 0.12.1 - 2026-11-28

### Fixed

- Files a package includes into itself (e.g. `presets/hyperbolic.jl` through `set_stat_preset!("hyperbolic")`) are
  neither recorded nor refused by the include tracking (#82). Since 0.12.0, an export whose sources loaded a stat
  preset copied the package file into the bundle (with machine paths) and the bundle then refused to load. When the
  package is the target module, its other files (a dev checkout's configurations) are still recorded and checked.

## 0.12.0 - 2026-11-27

### Added

- Configuration files and source bundles, in `src/ConfigFiles.jl` (#79, #80, #81); PDEStudio's CSV export and reload
  and HyperCloud's `@sim` use them:
  - `param_literal(v)`: the literal of a parameter value that `str2val` reads back with its type (`1.5f0`,
    `SA{Float64}[…]`, `:a => 1`, quoted text where bare text would read as something else). `val2str` stays the
    identity text.
  - `is_param_object(v)`: whether a file of values can only hold `v` as text.
  - `to_simulation_config(x, name)`: the configuration-file rule, a `SimulationConfig` or a function without
    arguments returning one; anything else is an `ArgumentError`.
  - `load_config_file(path; mod, within, included)` runs a configuration file, applies the rule and puts the file
    last in `sources`; `include_sources(sources; mod, within)` includes sources as a run does and returns every
    included file. With `within` (a folder, or a list of files), an include of anything else is refused before that
    file runs.
  - `bundle_sources(sources, dir; extra)` copies the sources and the files they include into a folder, keeping
    relative paths; `bundle_digest(sources; extra, label = "")` is the SHA-256 digest of such a bundle (contents and
    relative paths, the same for originals and copies).
  - `load_config_function(name)`: the configuration a named function of the target module builds, resolved like
    solvers.
- Include recording uses `Base.include_callbacks` (marked experimental in Julia); it sees `include` and `evalfile`,
  not includes in other tasks or evaluated text. Only a package's `src/` and `ext/` are exempt (#81).

### Changed

- `run_all_simulations` loads its sources through `include_sources`, with the same order and errors (#79).

No change to hashes, stored data, `val2str` or `str2val`.

## 0.11.0 - 2026-11-26

### Changed

- A reference (with `calculate_stats = true`) or post-processor (with `post_process = true`) that the configuration
  names but that doesn't resolve in the target module is an error before anything runs (#77). Before, the run went
  on without it and only warned, so the reference layer stayed empty. The error names the function, the target module
  and the fix (a wrapper in the configuration's source, or `set_target_module!`). Name resolution itself is unchanged:
  imported names are still refused.

## 0.10.0 - 2026-11-26

Breaking: a new file format (4) for the statistics layers, without migration, and stricter parameter values. No hash
changes.

### Added

- **Statistics layers** (#68, #70, #72). Statistics are grouped by what produced them, each layer computed from
  the ones above it: `:simulation` (the solution, what the solver attached, statistics added by hand, registered
  statistics of the data alone), `:reference` (registered statistics that use the reference) and `:postprocess`
  (what post-processors added). The layer of a registered statistic follows its `calc_stat` signature:
  `calc_stat(::Val{name}, fixed, u, domain)` is a data statistic, the form with `ana` before `domain` a reference
  statistic. The presets `mass`, `l1norm`, `l2norm` and `wave_height` are data statistics. New API: `stat_layer(data,
  name)` and `layer_stats(data, layer)`; `data.stats` stays one dictionary.
- Records travel with the statistics in the dataset's metadata (`:stat_records` with the solution digest, the
  parameter hash and a fingerprint of everything above the post-processing layer; `:postprocessed` with the keys each
  post-processor added). A dataset saved after its solution or parameters changed loses the statistics that
  described the old ones.
- New pipeline runs record the configuration file's digest on its own (`metadata[:configuration_source]`), so a helper
  that becomes the configuration file counts as changed code (#65). `:sources`, `:configuration_source` and
  `:provenance` are reserved and restored after a post-processor (#67).

### Changed

- **File format 4, no backwards compatibility** (#74, #76). A version reads and writes only its own format. Files of
  any other format aren't part of the store: lookups, listings, loads, `find_sim_data`, `delete_sim_data`,
  `sim_data_table` and `import_sim_data` skip or refuse them, a save or run of their parameters is refused with a
  message naming the file, and `tidy_sim_data` lists them as foreign. Stores written by 0.9 and earlier have to be
  converted outside PDEStudioCore (keep solutions and solver statistics, drop derived statistics, write format 4) or
  recomputed.
- Post-processors see only the simulation and reference layers: their own earlier statistics and other
  post-processors' are set aside while they run, so they need not be idempotent. They may not change or remove a
  statistic (or its kept dimensions or shape) of the layers above. They run again when the layers above change,
  also after statistics were changed by hand, or when their code changed (`:outdated` under `:warn`, rerun under
  `:recompute`). A post-processor that assigns `data.stats = …` no longer loses another post-processor's results.
- `add_stat!` and solvers can't use registered statistic names; names are unique across the layers (#68).
- Reference statistics aren't evaluated without a reference (no fallback values), and `calculate_all_stats!(data,
  ref)` evaluates all reference statistics on each call (#68). It returns the dataset (#70). The reference factory is
  built only when reference statistics are due (#70).
- Statistics recorded as evaluated without a reference are evaluated again when a reference is configured; an
  evaluation without a reference records the reference as unknown (#63, #65).
- A registered statistic without any `calc_stat` method is an error, with or without a reference (#70).
- **Stricter parameter values** (#63, #65, #67): numbers are `Int64`, `Float64` (`Float32`/`Float16` stored as
  `Float64`, as before) or `Bool`, also inside arrays, tuples and ranges; other number types are refused ("convert it
  for the parameters"). `Dict` keys are `Symbol`, `String` or `Int64`. Sets are refused. Characters must be `Char`.
  `nothing` and `missing` are values only on their own, not inside a container or an identity (use the types
  `Nothing`/`Missing`, as HyperCloud's identities do). Type parameters of types in parameters must be `Symbol`, `Char`,
  `Int64`, `Bool`, a non-NaN float or `nothing`. The stored parameter sets checked (7308 in our stores) pass these
  rules and keep their hashes.
- `sources` is a set of helper files plus the configuration file last, which may override them; a run records their
  digests, not the order. A file listed twice (also through a symbolic or hard link) is refused (#63, #65, #67).
- A sweep whose values are stored alike (`Any[1.5f0, 1.5]`) is refused with the key named (#63).
- The presets and `check_data` are documented for magnitudes up to about `1e150` (#67).

### Fixed

- L2 statistics no longer overflow or underflow for large or small values: they are scaled only where the plain sum
  would overflow, so normal results are bit-identical, and a tiny representable norm is no longer rounded to 0 (#70,
  #72, #76). A component with a NaN value gives NaN. The integration measure must be a normal float (or exactly zero);
  otherwise the L2 statistics are an error (#74).
- Saving the same data keeps its statistics records; deleting a statistic and saving drops its record, so the
  pipeline computes it again (#63, #65, #67).

## 0.9.0 - 2026-11-24

Breaking: a written store contract, declared identities for custom types in parameters, and refused inputs. Hash
format 4 and file format 3 are unchanged; stored parameter sets without module prefixes keep their hashes.

### Added

- **Declared parameter identity** (#52, #54). `param_identity(x)` returns a `NamedTuple` of the data that identifies a
  value of a custom type; only that is stored and hashed. `@param_struct T` (or in front of a struct definition)
  declares all stored fields as the identity; its stored text is `TypeName(field=value, …)`, the text earlier versions
  wrote, so declaring existing types keeps their runs' names. Identity field names must be Julia identifiers.
- **The store contract** in `docs/src/data.md` ("The contract") and the identity rules ("What identifies a parameter
  value"), pinned by a corpus test of 22 values (#45, #52).

### Changed

- **Strict parameters** (#46, #52, #56, #58, #60). Functions and values of custom types without a declared identity
  are refused, also nested; the error gives the parameter path. Named tuples are refused (use a `Dict`). `Dict` keys
  are of one plain type: `Symbol`, `String` or a Base integer type. HyperCloud had to declare its boundary-condition
  types before it could use this release. Store filters go through the same check (#54).
- Types in parameters are identified by their name only, without module paths (#46, #48, #50, #52): the type text is
  parsed and module paths removed from the expression tree, so the hash no longer depends on what is visible in
  `Main` (e.g. `SVector` with and without `using StaticArrays`). A struct without fields keeps its type parameters
  (`Limiter{:minmod}`). Parameters that held a module path or a parametric fieldless struct get a new hash; none of
  the 4432 parameter sets in our stores did.
- `generate_tasks` refuses two different tasks with the same hash instead of merging them (#46).
- `import_sim_data` loses `prompt_keys` and `overwrite` and imports only from outside the data folder (#45). With
  `remove_keys` the data and all records are copied as they are; to change a value that matters, rerun the solver.
- The data folder holds no symbolic links: a link at a run's name is never taken for the run, written through or
  replaced; `tidy_sim_data` lists links (#45). `load_sim_data(prefix)` skips links (#46).
- Data is floating point: `DomainInfo` and `AbstractSimData` require `T <: AbstractFloat` (#45).
- Preset statistics sum in at least `Float64` and convert back (#42): `Float16` no longer overflows and `Float32`
  results are more accurate (and can differ in the last bits); `Float64` results are identical. The particle scatter
  accumulates in at least `Float64` (#50) and is documented up to magnitudes of about `1e296` (#52).
- A post-processor that changes the parameters or the solution fails and nothing is saved; it may add statistics and
  metadata (#42, #48). Solvers and reference factories get copies of the parameters (#44).
- An edit of the reference's file follows `on_changed_sources` like the other passes instead of re-evaluating every
  file (#46). The statistics of a file belong to one reference record: under `:warn`, outdated statistics are kept
  only while none is missing, otherwise all are evaluated again (`:refreshed`) (#50). Statistics no longer registered
  are dropped when a file's statistics are evaluated again (#52).
- `save_sim_data` without `overwrite` never replaces a stored file and says so when `verbose` (#46).
- A registered statistic without a `calc_stat` method is an error instead of being recorded as evaluated (#46).
- `relative_mass` is NaN only where the reference's mass is negligible against its L1 norm (#46).
- Methods named like references (`baseline`, `true…`, `exact…`) are reported once per session (#46).
- The API reference is split into "Data and Statistics" and "Configuration, Storage and Pipeline" (#54).

### Fixed

- A rewrite of a stored file keeps every entry, including JLD2 attributes and empty groups, or fails and leaves the
  file unchanged (#42, #44).
- Stored files whose parameters this version doesn't accept are foreign: skipped by lookups and listings, listed by
  `tidy_sim_data`, reported by `import_sim_data` (#60).
- `Float16` spacing of Eulerian and Lagrangian data no longer overflows (#42).
- Complex data gets a clear error (#46).

### Removed

- The dependencies FileIO, Random and StatsBase (unused) (#46).

## 0.8.0 - 2026-11-24

Breaking: hash format 4 renames every data file; runs of earlier versions are brought over with `import_sim_data`.

### Added

- `import_sim_data(source; filter_pairs, remove_keys, prompt_keys, overwrite)` copies runs from a file or folder into
  the store under their names, atomically, without changing the source (#34). Each source is checked (a dataset whose
  parameters, kind and shape match) and installed from a checked copy; symbolic links at a destination are neither
  written through nor replaced; filters are applied before the dataset is loaded (#36, #39).

### Changed

- **One file per run, hash format 4** (#34). A run is stored as `data/<hash>.jld2`, without timestamp or counter. The
  hash digests a type-tagged, length-prefixed encoding of the normalised parameters, so `true`/`1`, `"1"`/`1`,
  `[1 2]`/`[1, 2]`, `nothing`/`"nothing"` and `0.0`/`-0.0` all differ. Lookups compare the stored parameters by the
  same encoding. A file at a run's name that holds other parameters, or whose parameters can't be read, is never
  replaced; saving raises an error naming it, and the pipeline checks this before running.
- `tidy_sim_data` never deletes data: it removes temporary files of killed writes and lists foreign files, and returns
  `(temp_files, foreign)` instead of `(duplicates, temp_files)` (#34).
- `find_sim_data`, `delete_sim_data` and `sim_data_table` see only files at their own name; `sim_data_table` takes
  `created` from the provenance (#34). Their filters compare values by the hash encoding, so `1` matches neither
  `true` nor `1.0` (#36).

### Removed

- `rehash_sim_data`; use `import_sim_data(old_data_folder)` (#34).

## 0.7.1 - 2026-11-23

### Fixed

- `rehash_sim_data` compares stored parameters by the text the hash digests (`true` is no longer taken for `1`),
  re-reads files that may be replaced, stages moves in a folder and restores them after a failure or interruption, and
  skips links into the batch (#31).
- `tidy_sim_data` groups duplicates by the parameters the files hold and never removes unreadable files; before, it
  could delete the only correct result (#31).
- `Float16` particle extents and integer or rational coordinates of directly constructed domains (#31).

## 0.7.0 - 2026-11-23

Breaking: hash format 3 renames every data file; there is no compatibility layer for earlier versions.

### Changed

- **Hash format 3** (#24, #27). The hash text has a header naming the format, one line per parameter with the key as
  `repr`, every top-level string quoted, and `nothing`/`missing` written apart from `Nothing`/`Missing`. Every file
  name changes and differs from all names of earlier versions, so old files are never found. Files of 0.5 to 0.7
  (file format 3) can be renamed with `rehash_sim_data` (on a copy first), or recomputed.
- Lookups and saves compare the stored parameters, so a file is never returned for, or replaced by, other parameters;
  an unreadable data file is not found and the run is computed again (#27).
- Datasets keep a deep copy of their parameters (#24).
- The `:derived` mark is removed only when `save_sim_data` actually writes (#24).
- Built-in Burgers examples with `T = 0` return the initial snapshot; a negative `T` throws (#24).

### Fixed

- `Float16` scatter and bounds no longer flatten or overflow (#24, #27).

### Removed

- `upgrade_sim_data` and reading files of PDEStudioCore 0.4 (file format below 3); upgrade those with 0.6 (#24).
- The legacy-hash lookup of 0.6.3 (#24).

## 0.6.3 - 2026-11-23

### Changed

- `calculate_hash` quotes a top-level string whose text reads as another value (`"1"`, `"true"`, `"Float32"`, `":a"`),
  so it no longer shares a run with that value (#22). Such runs get new hashes; their old files are still found, and
  `rehash_sim_data()` renames them.
- The statistics of files evaluated with a reference are evaluated once more: a new file entry
  `"evaluated_reference"` records the reference (name, package version, digest of its file), and statistics evaluated
  with another or an unrecorded reference are evaluated again (#22).
- `mass_error` in the preset returns the measured error instead of flooring it at `1e-9`; exactly conserved runs now
  show round-off or `0` (#22).
- Tasks whose solver failed or returned nothing are skipped by the statistics and post-processing passes, with the new
  outcome `:not_run` in `RunSummary.stats` / `.postprocessing` (#22).
- `add_stat!` throws a `DimensionMismatch` for a single value with non-empty `kept_dims` (#22).

### Fixed

- The solver gets a copy of its parameters instead of mutating the caller's arrays (#22).
- Cached conversions keep their `:derived` mark; `Float16` scatter no longer gives NaN; `:relative_mass` is dropped only
  when every component is NaN; a zero-byte file no longer aborts the summary; table columns are chosen from the union
  of all files' parameters; `check_data` works on `BigFloat`; the upwind example is correct for `c < 0` (#22).

## 0.6.2 - 2026-11-23

### Added

- `joint_sweep(key => values, ...)` sweeps several parameters together as one dimension of a sweep (#20). It returns
  an entry with a key joining the parameters with `&` and tuples of values, so it is stored, hashed and written to
  configuration files like any sweep. The generated runs have the parameters, and hashes, of configurations with these
  values set. No hash changes for keys without `&`.

## 0.6.1 - 2026-11-20

### Added

- `RunSummary.files`: the data file of each task, or `nothing` where nothing usable is stored (#18). After a dry run
  it lists the stored results a configuration needs, so they can be copied into another save path; the printed report
  gets a line `stored: n of m result(s)`.

### Changed

- `run_all_simulations` warns once per session about results made with other source code (#18).

## 0.6.0 - 2026-11-16

### Changed

- `resolve_dynamic_function` resolves only names the target module (or a submodule) defines itself; imported bindings
  (`Base`, PDEStudioCore, other packages) are refused with a warning (#13). Code that named a solver of a `using`'d
  package needs a wrapper in the target module.
- Cache hashes change for some string parameters (#13): an empty string inside a container is written `""` (was
  `<empty>`), and a top-level string that reads as further `key => value` pairs, or `"<empty>"`, is quoted. Such cached
  results are recomputed unless `rehash_sim_data` renames them; other strings keep their hashes.
- References and conversions are marked `metadata[:derived]` and never saved as the run's data by
  `calculate_all_stats!` (#13).
- `str2val` follows Julia's literal semantics for integer powers (`"10^-6"` is a float; a result the base type can't
  hold is refused) (#13).

### Fixed

- A Lagrangian `force_overwrite = true` drops statistics not defined for the data's representation (#13).

Earlier releases (0.1.0 to 0.5.0) are described in the
[GitHub releases](https://github.com/industrial-math/PDEStudioCore.jl/releases) and the git history.

[Unreleased]: https://github.com/industrial-math/PDEStudioCore.jl/compare/v0.12.3...HEAD
