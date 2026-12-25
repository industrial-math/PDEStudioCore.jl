# Release notes

Short notes for each release: what to check before upgrading and what is new. The [changelog](CHANGELOG.md) has the
full list with measurements and the reasoning; [PDEStudio.jl](https://github.com/industrial-math/PDEStudio.jl) and
[HyperCloud.jl](https://github.com/industrial-math/HyperCloud.jl) have their own notes. Before 1.0 a minor release
may break.

## Unreleased

## 0.12.5 - 2026-12-25

- **New:** `cache_enabled()` reads the conversion-cache switch, and `set_save_path!(path; create = false)` sets the
  save path without creating folders.

## 0.12.4 - 2026-12-25

- **New:** `config_from_files(files; labels)` turns stored runs into one configuration (one method per file), so
  they can be looked at without the solver or the code that made them.

## 0.12.3 - 2026-12-09

- **Changed results for particle data:** statistics of Lagrangian data integrate with the solver's `:volumes` where
  the data has them (one value per particle and step), otherwise with the domain's volume over each step's particle
  count. Mass and norms can change by a few percent. Stored statistics keep the old values until you run with
  `force_stats = true`. Custom `calc_stat` methods can take the new keyword `measure`.
- **Stricter input:** parameter values that used to be stored as text are refused (containers of types `str2val`
  can't read, such as `split(...)` results or vectors of ranges, `Pair`s, unreadable type values), as are non-finite
  axes, non-tensor coordinate grids and a `String` and `Symbol` key of the same name. Accepted values keep their
  hashes.
- `resample_eulerian` and `convert_to_eulerian` give different results near NaN nodes and when particles are added
  over time; conversions cached with `enable_cache!(true)` keep the old values until the run is saved again.
- Interpolations.jl is no longer a dependency.

## 0.12.2 - 2026-11-30

- `import_sim_data(source; postprocessing = false)` copies runs without the statistics their post-processors added.

## 0.12.1 - 2026-11-28

- Exports whose sources load a stat preset (`set_stat_preset!`) can be loaded again.

## 0.12.0 - 2026-11-27

- New API for configuration files and bundles: `param_literal`, `is_param_object`, `to_simulation_config`,
  `load_config_file`, `load_config_function`, `include_sources`, `bundle_sources` and `bundle_digest`. Needed by the
  PDEStudio and HyperCloud releases that export and load self-contained configurations. No hash or file changes.

## 0.11.0 - 2026-11-26

- A reference or post-processor that the configuration names but that doesn't resolve in the target module is now an
  error before anything runs, instead of a warning. Define a wrapper in the configuration's source if you named an
  imported function.

## 0.10.0 - 2026-11-26

- **New file format 4, no migration:** files written by 0.9 and earlier are not found, loaded or replaced. Convert
  the store outside PDEStudioCore (keep solutions and solver statistics, drop derived statistics) or recompute.
  Hashes are unchanged.
- **Statistics layers** (simulation, reference, post-processing): a `calc_stat` method without `ana` is a statistic of
  the data alone and survives reference changes; drop `ana` from such custom statistics. `add_stat!` and solvers
  can't use registered statistic names, and reference statistics aren't evaluated without a reference. New:
  `stat_layer` and `layer_stats`.
- Post-processors may add statistics but not change those of the layers above, and run again when those change.
- **Stricter input:** numbers in parameters are `Int64`, `Float64` (or `Float32`/`Float16`, stored as `Float64`) and
  `Bool`; `Dict` keys are `Symbol`, `String` or `Int64`; sets, non-`Char` characters and `nothing`/`missing` inside
  containers are refused. A source file listed twice is refused.

## 0.9.0 - 2026-11-24

- **Declare your types:** custom types in parameters need `param_identity` or `@param_struct`, otherwise they are
  refused; functions and named tuples are refused too. `@param_struct` writes the text earlier versions stored, so
  declared types keep their runs' names. HyperCloud needs a release that declares its boundary conditions.
- Types in parameters are identified by name, without module paths; parameters that held a module path get a new hash.
- `import_sim_data` lost `prompt_keys` and `overwrite` and imports only from outside the data folder. The data folder
  must not contain symbolic links, and data must be floating point.
- A post-processor that changes the solution or the parameters fails. `Float32` statistics are summed in `Float64`
  and can differ in the last bits.
- Dependencies FileIO, Random and StatsBase were removed.

## 0.8.0 - 2026-11-24

- **Hash format 4:** every data file gets a new name, `data/<hash>.jld2`. Bring runs of 0.5 to 0.7 over with
  `import_sim_data(old_data_folder)`; `rehash_sim_data` is removed.
- `tidy_sim_data` never deletes data and returns `(temp_files, foreign)`. Store filters compare values by type (`1`
  no longer matches `true` or `1.0`).

## 0.7.0 - 2026-11-23

- **Hash format 3:** every data file gets a new name and old files aren't found. Rename files of 0.5 to 0.7 with
  `rehash_sim_data` (on a copy first) or recompute. Files of 0.4 are no longer read and `upgrade_sim_data` is removed.

## 0.6.3 - 2026-11-23

- String parameters whose text reads as another value (`"1"`, `"true"`) get new hashes; `rehash_sim_data()` renames
  their files.
- The first statistics run after upgrading re-evaluates statistics computed with a reference. `mass_error` is no
  longer floored at `1e-9`. `RunSummary` can report `:not_run`, and `add_stat!` refuses a scalar with `kept_dims`.

## 0.6.2 - 2026-11-23

- `joint_sweep` sweeps several parameters together as one dimension. No hash changes.

## 0.6.1 - 2026-11-20

- `RunSummary.files` lists the data file of each task, also after a dry run.

## 0.6.0 - 2026-11-16

- Solvers, references and post-processors resolve only if the target module defines them; imported names are
  refused.
- Some string parameters get new hashes (empty strings in containers, strings that look like `key => value` pairs);
  `rehash_sim_data` renames their files.
