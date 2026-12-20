# EnsGen C API reference

Version 1.2.0. Everything a host program uses is in one header, `ensgen.h`. It is C (C99) with C linkage, opaque
handles and integer status codes, and no C++ exception crosses it. `examples/host.c` walks through the whole
lifecycle. The build test `api_docs` checks that every function and type in the header has a section here, and the
unit tests check that every configuration key is in the table at the end.

- [Using the library](#using-the-library)
- [Conventions](#conventions)
- [Lifecycle](#lifecycle): `ens_version`, `ens_create`, `ens_destroy`, `ens_last_error`, `ens_free`
- [Configuration](#configuration): `ens_set_*`, `ens_get_*`, `ens_load_config`, `ens_add_compartment`,
  `ens_set_observed_species`, `ens_load_process_library`, `ens_load_process_library_string`, `ens_add_seed_model`
- [Data](#data): `ens_data_request`, `ens_timeseries`, `ens_get_data_request`, `ens_push_data`
- [Run control](#run-control): `ens_status`, `ens_get_status`, `ens_wait`, `ens_stop`
- [Results](#results): `ens_get_member_count`, `ens_get_member_fitness`, `ens_export_member_antimony`,
  `ens_get_member_parameters`, `ens_simulate_member`
- [Configuration keys](#configuration-keys)

## Using the library

Install the library, then use the CMake package:

```
cmake -S ensgen -B build -DCMAKE_BUILD_TYPE=Release -DENSGEN_BUILD_TESTS=OFF
cmake --build build --config Release
cmake --install build --config Release --prefix <prefix>
```

```cmake
find_package(ensgen 1 REQUIRED)      # with -DCMAKE_PREFIX_PATH=<prefix>
target_link_libraries(my_host PRIVATE ensgen::ensgen)
```

The install contains `include/ensgen.h`, the shared library (`lib/libensgen.so.1`, `lib/libensgen.1.dylib`, or
`bin/ensgen.dll` with its import library `lib/ensgen.lib`), the CMake package in `lib/cmake/ensgen`, and this file,
the README and the example in `share/doc/ensgen`. Without CMake, compile with `-I<prefix>/include` and link
`-L<prefix>/lib -lensgen` (on Windows, `ensgen.lib`, with `ensgen.dll` on the `PATH` or next to the program). The
library links the platform's thread library (pthreads), so the host must link it too.

The static library (`ensgen_static`, the only one in a WebAssembly build) is for EnsGen's own tests and is not
installed. A program that links it defines `ENSGEN_STATIC` before including `ensgen.h` (the CMake target does this)
and links with a C++ linker.

**Versions.** `ENSGEN_VERSION_MAJOR`, `ENSGEN_VERSION_MINOR`, `ENSGEN_VERSION_PATCH` and `ENSGEN_VERSION_STRING` give
the header's version. Within one major version the C ABI only grows: functions, configuration keys and enum values
are added, never changed or removed, and the structs keep their layout. The shared library's soname carries the
major version, and the CMake package accepts any version with the requested major (`SameMajorVersion`).

## Conventions

- **Status codes.** Every function that returns `int` returns one of:

  | Code | Value | Meaning |
  | --- | --- | --- |
  | `ENS_OK` | 0 | Success |
  | `ENS_TIMEOUT` | 1 | `ens_wait` timed out; not an error |
  | `ENS_ERR_ARG` | -1 | Bad argument: NULL pointer, unknown key, wrong type, value out of range, bad data |
  | `ENS_ERR_STATE` | -2 | Not allowed in the handle's state (e.g. configuration after the run started) |
  | `ENS_ERR_PARSE` | -3 | A process library, seed model or config file has a syntax error |
  | `ENS_ERR_IO` | -4 | A file can't be opened or read |
  | `ENS_ERR_NOMEM` | -5 | Out of memory |
  | `ENS_ERR_INTERNAL` | -6 | An internal error; the handle moves to STOPPED |

- **Errors.** After a failure, `ens_last_error(h)` gives a message for the calling thread. Parse errors name the file
  (or `<string>`) and the line. A failed call changes nothing: a file is loaded all or nothing, and a rejected push
  leaves the data as they were. Failures inside a run (failed simulations, abandoned runs) are counted in
  `ens_status` and are never returned as errors.
- **Threads.** Every function may be called from any thread. Calls on one handle are serialized by a lock inside it.
  `ens_wait` and `ens_stop` wait without holding that lock, so other threads can read the status meanwhile.
- **Memory.** Input arrays and strings are copied before the call returns; the caller may free them at once.
  Strings returned through `char**` (`ens_get_string`, `ens_export_member_antimony`) and the arrays of
  `ens_get_member_parameters` are freed with `ens_free`.
  Pointers inside an `ens_data_request` belong to the handle.
- **Strings** are UTF-8 and NUL-terminated.
- **Names.** Compartment names and the entity part of a species id are identifiers (letter or `_`, then letters,
  digits or `_`). A species id is `<entity>_<compartment>`, e.g. `Cyt_tissue` for entity `Cyt` in compartment
  `tissue`.
- **Handle states.**

  | State | Value | Meaning | Entered by |
  | --- | --- | --- | --- |
  | `ENS_CONFIGURING` | 0 | Library, compartments, observed species and keys may be set | `ens_create` |
  | `ENS_RUNNING` | 1 | Workers are evolving members | The first `ens_push_data`; any push while COMPLETE |
  | `ENS_COMPLETE` | 2 | Every member is below `fitness.threshold` on the latest data | The scheduler |
  | `ENS_STOPPED` | 3 | Halted; no more work is done | `ens_stop`, `ensemble.max_failed_runs` reached, an internal error |

## Lifecycle

### `ens_version`

```c
const char* ens_version(void);
```

The library's version, `"MAJOR.MINOR.PATCH"`. A static string; never NULL. Compare it with `ENSGEN_VERSION_STRING`
to detect a program built against a different header.

### `ens_create`

```c
ens_handle* ens_create(void);
```

Creates a handle in CONFIGURING with every key at its default. Returns NULL only if out of memory; then
`ens_last_error(NULL)` says so. A host may use several handles at once; they share nothing.

### `ens_destroy`

```c
void ens_destroy(ens_handle* h);
```

Stops the workers (waiting at most about one generation), then frees the handle and everything it owns, including
the members. Pointers obtained from the handle (`ens_data_request.species`, `ens_last_error`) become invalid; strings
and arrays already returned by `ens_get_string`, `ens_export_member_antimony` or `ens_get_member_parameters` stay
valid until `ens_free`. NULL is ignored. No
other call on `h` may run at the same time or follow.

### `ens_last_error`

```c
const char* ens_last_error(ens_handle* h);
```

The message of the calling thread's last failed call on `h`; an empty string if there was none. With `h` NULL: the
message of the calling thread's last call made with a NULL handle, or of a failed `ens_create`. Never NULL. The
string stays valid until the same thread's next EnsGen call.

### `ens_free`

```c
void ens_free(void* p);
```

Frees a string or array returned by `ens_get_string`, `ens_export_member_antimony` or `ens_get_member_parameters`.
NULL is ignored.

## Configuration

All configuration calls are allowed only in CONFIGURING; afterwards they return `ENS_ERR_STATE`. The `ens_get_*`
calls work in every state. Keys are listed under [Configuration keys](#configuration-keys).

### `ens_set_int`

```c
int ens_set_int(ens_handle* h, const char* key, int64_t v);
```

Sets an int key. `ENS_ERR_ARG` if the key is unknown, isn't an int key, or `v` is out of its range; the message
names the key and the range.

### `ens_set_double`

```c
int ens_set_double(ens_handle* h, const char* key, double v);
```

Sets a double key. Errors as for `ens_set_int`. Checks that involve two keys (`fitness.kill_threshold` >=
`fitness.threshold`, `data.t_end` > `data.t_start` when set) are made when the run starts, so keys can be set in any
order.

### `ens_set_bool`

```c
int ens_set_bool(ens_handle* h, const char* key, int v);
```

Sets a bool key: 0 is false, anything else true. Errors as for `ens_set_int`.

### `ens_set_string`

```c
int ens_set_string(ens_handle* h, const char* key, const char* v);
```

Sets a string key; for keys with a fixed set of values, `v` must be one of them. The test-only list key
`debug.push_at_generation` is set from text, e.g. `"100"` or `"10,20"`. Errors as for `ens_set_int`.

### `ens_get_int`

```c
int ens_get_int(ens_handle* h, const char* key, int64_t* out);
```

Reads an int key's current value (its default if it was never set). `ENS_ERR_ARG` if the key is unknown, isn't an
int key, or `out` is NULL.

### `ens_get_double`

```c
int ens_get_double(ens_handle* h, const char* key, double* out);
```

Reads a double key. Errors as for `ens_get_int`.

### `ens_get_bool`

```c
int ens_get_bool(ens_handle* h, const char* key, int* out);
```

Reads a bool key as 0 or 1. Errors as for `ens_get_int`.

### `ens_get_string`

```c
int ens_get_string(ens_handle* h, const char* key, char** out);
```

Reads a string key into a new string, which the caller frees with `ens_free`. Errors as for `ens_get_int`.

### `ens_load_config`

```c
int ens_load_config(ens_handle* h, const char* path);
```

Loads `key = value` lines from a text file. `#` starts a comment; a string containing `#` is quoted. The file is
loaded all or nothing. `ENS_ERR_IO` if it can't be read, `ENS_ERR_PARSE` for a malformed line and `ENS_ERR_ARG` for
an unknown key or bad value; the message gives the file and line.

```
# EnsGen configuration
ensemble.size = 20
fitness.threshold = 1.0      # a comment can follow a value
init.observed_from_data = true
```

### `ens_add_compartment`

```c
int ens_add_compartment(ens_handle* h, const char* name, double volume);
```

Adds a compartment. Models live in the compartments the host adds; EnsGen doesn't evolve compartments. `ENS_ERR_ARG`
if the name isn't an identifier or is already used, or the volume isn't positive and finite.

### `ens_set_observed_species`

```c
int ens_set_observed_species(ens_handle* h, int n, const char** ids);
```

Sets the `n` species the data will contain, as species ids (`<entity>_<compartment>`, e.g. `A_cell`). Each one's
compartment must have been added by the time of the first push. Every model has all of them; fitness compares them
with the data. Replaces an earlier list. `ENS_ERR_ARG` for `n` < 1, a NULL or empty id, or an id listed twice.

### `ens_load_process_library`

```c
int ens_load_process_library(ens_handle* h, const char* path);
```

Loads a process library file, normally the `curated.ant` that plbuild writes (format: README, "Process library").
Several files may be loaded; process ids must be unique across all of them. The run draws every reaction from the
loaded processes; at least one library must be loaded before the first push. `ENS_ERR_IO` if the file can't be read,
`ENS_ERR_PARSE` with file and line for a format error; the file is loaded all or nothing.

### `ens_load_process_library_string`

```c
int ens_load_process_library_string(ens_handle* h, const char* text);
```

As `ens_load_process_library`, from text in memory; error messages name it `<string>`.

### `ens_add_seed_model`

```c
int ens_add_seed_model(ens_handle* h, const char* antimony_subset_text);
```

Adds a starting model, in the restricted Antimony that EnsGen exports (so an exported member can seed a new
ensemble). Used when `init.mode` is `seed`: each run's population starts from the seed models and mutants of them.
Parts of a seed not connected to an observed species are removed. The compartments must be added first
(`ENS_ERR_STATE` otherwise), and the model may use only those compartments (`ENS_ERR_ARG`). `ENS_ERR_PARSE` with the
line for a syntax error.

## Data

### `ens_data_request`

```c
typedef struct {
    int          n_species;
    const char** species;
    double       t_start, t_end;
    int          n_points;
} ens_data_request;
```

What EnsGen asks the host to fetch: the observed species (`n_species` ids in `species`), the time span `t_start` to
`t_end` and `n_points`. `t_end` 0 and `n_points` 0 mean not set. The pointers belong to the handle and stay valid
until the observed species are set again or the handle is destroyed.

### `ens_timeseries`

```c
typedef struct {
    int            n_species;
    const char**   species;
    int            n_points;
    const double*  times;    /* n_points */
    const double*  values;   /* n_points x n_species, row-major */
    const double*  sigma;    /* optional, same shape; NULL = default */
    const uint8_t* missing;  /* optional, same shape; 1 = missing */
} ens_timeseries;
```

One push of data. `species` names the columns: any subset of the observed species, in any order. `values[p *
n_species + s]` is species `s` at `times[p]`. `sigma`, if given, is each point's standard deviation (positive);
otherwise sigma = `fitness.rel_sigma` x the species' largest |value| in the data. A point marked `missing` gives no
value, and its entry in `values` may be anything.

### `ens_get_data_request`

```c
int ens_get_data_request(ens_handle* h, ens_data_request* out);
```

Fills `out`. In this version it echoes the observed species and the keys `data.t_start`, `data.t_end` and
`data.n_points`; the call exists so that a later version can ask for different data without changing the API. Pushed
data may have any time points. `ENS_ERR_ARG` if `out` is NULL.

### `ens_push_data`

```c
int ens_push_data(ens_handle* h, const ens_timeseries* ts);
```

Copies the data into the handle's data store as a new data version and returns at once; the work happens on
EnsGen's threads.

The members are continuous ODEs without events, so data with jumps (for example from a model whose events reset a
species) can't be fitted: no member converges, and the ensemble stops after `ensemble.max_failed_runs` failed runs
(with 0, it never stops).

- A point at a new time is added; a point at a time already in the store replaces that species' value (and sigma).
  A missing point leaves an existing value in place. Within one push a repeated time: the later row wins.
- **The first push starts the run** (CONFIGURING to RUNNING). It first checks the setup: a library loaded, a
  compartment added, observed species set, the configuration consistent, a seed model if `init.mode` is `seed`. If
  anything is wrong it returns `ENS_ERR_ARG` ("cannot start: ..."), and the handle stays in CONFIGURING with its data
  unchanged, so the host can fix the setup and push again.
- **Later pushes** (streaming): every run switches to the new data at its next generation and re-evaluates its
  population. Each converged member is re-scored: below `fitness.threshold` it stays; between that and
  `fitness.kill_threshold` its slot resumes from it (at most `run.resume_max_generations` generations); at or above
  `fitness.kill_threshold` it is discarded and the slot starts over. A push while COMPLETE returns the handle to
  RUNNING.
- `ENS_ERR_ARG` for a species that isn't observed or is listed twice, arrays of the wrong size, NULL `species`,
  `times` or `values`, a non-finite time or value (unless missing), or a sigma that isn't positive; the store is then
  unchanged. `ENS_ERR_STATE` if the observed species were never set or the handle has stopped.

## Run control

### `ens_status`

```c
typedef struct {
    int     state;
    int     n_target, n_converged, n_evolving, n_resuming;
    int     n_failed_runs;
    int64_t data_version;
    double  best_fitness, worst_member_fitness;
} ens_status;
```

| Field | Meaning |
| --- | --- |
| `state` | `ENS_CONFIGURING`, `ENS_RUNNING`, `ENS_COMPLETE` or `ENS_STOPPED` |
| `n_target` | `ensemble.size` |
| `n_converged` | Slots holding a member that fits the latest data |
| `n_evolving` | Slots with a fresh run |
| `n_resuming` | Slots with a run resumed from a member after new data |
| `n_failed_runs` | Runs abandoned so far (compared with `ensemble.max_failed_runs`) |
| `data_version` | Number of pushes accepted (0 before the first) |
| `best_fitness` | Lowest F among the converged members; +inf if none yet |
| `worst_member_fitness` | Highest F among the converged members; +inf if none yet |

### `ens_get_status`

```c
int ens_get_status(ens_handle* h, ens_status* out);
```

Fills `out` with the handle's current status. Cheap; may be called at any rate, including while another thread is in
`ens_wait`. `ENS_ERR_ARG` if `out` is NULL.

### `ens_wait`

```c
int ens_wait(ens_handle* h, int timeout_ms);
```

Waits until the handle is COMPLETE. `timeout_ms` < 0 waits without a limit; 0 only checks. Returns `ENS_OK` when
COMPLETE, `ENS_TIMEOUT` if still running when the time is up, and `ENS_ERR_STATE` if the handle has stopped, with the
reason in the message (e.g. `ensemble.max_failed_runs` reached), or if no data has been pushed.

**WebAssembly without pthreads** (the default Emscripten build) has no worker threads. There the evolution runs on
the calling thread inside `ens_wait`, and nothing happens between calls. One `ens_wait` call runs until the ensemble
is complete or stopped, so `timeout_ms` does not interrupt it and no other call can run at the same time; in a
browser, run EnsGen in a Web Worker. A build with Emscripten pthreads uses the normal thread pool and honors the
timeout.

### `ens_stop`

```c
int ens_stop(ens_handle* h);
```

Moves the handle to STOPPED and returns once the workers have stopped: each run stops at its next generation, so this
takes at most about one generation. (In WebAssembly without pthreads it can't interrupt a running `ens_wait`; see
there.) Members that had converged stay readable. A stopped handle accepts no more data
or configuration. Stopping a handle that has no run yet is allowed.

## Results

The result calls read a snapshot of the converged members, in slot order, and may be called in any state, also
while the ensemble is still running. Member `i` refers to the snapshot at the time of the call: call
`ens_get_member_count` first, and expect the members to change after a push.

### `ens_get_member_count`

```c
int ens_get_member_count(ens_handle* h, int* n);
```

Sets `*n` to the number of converged members (0 before the first push). `ENS_ERR_ARG` if `n` is NULL.

### `ens_get_member_fitness`

```c
int ens_get_member_fitness(ens_handle* h, int i, double* f);
```

Sets `*f` to member `i`'s fitness F on the data it was last scored on: the mean squared normalized residual, without
the complexity penalty. A converged member has F < `fitness.threshold`. `ENS_ERR_ARG` if `i` is out of range or `f` is
NULL; `ENS_ERR_STATE` before the first push.

### `ens_export_member_antimony`

```c
int ens_export_member_antimony(ens_handle* h, int i, char** text);
```

Returns member `i` as a complete Antimony model, freed with `ens_free`. It loads in Tellurium and reproduces EnsGen's
trajectory when simulated from the start time in its header. The header comment gives the EnsGen version, `rng.seed`,
slot, attempt, data version, fitness and start time; then compartments, species with initial values (observed ones
at the values fitted to the data), reactions with explicit rate laws, and parameters. `// @...` comments carry the
library information, so the text can be passed back to `ens_add_seed_model`. Errors as for
`ens_get_member_fitness`.

### `ens_get_member_parameters`

```c
int ens_get_member_parameters(ens_handle* h, int i, int* n, char*** names, double** values);
```

Since 1.1.0. Gives member `i`'s `*n` parameters: their names in `*names` and their values in `*values`, in the order
and with the names of the Parameters section of `ens_export_member_antimony`. The values are the member's exact
doubles. `*names` is one block, the array and the strings it points to, so free it with one `ens_free`; free
`*values` with `ens_free` too. A member without parameters gives `*n = 0` and NULL arrays. On an error the outputs are
0 and NULL. `ENS_ERR_ARG` for a NULL output pointer; otherwise errors as for `ens_get_member_fitness`.

```c
int n; char** names; double* values;
if (ens_get_member_parameters(h, 0, &n, &names, &values) == ENS_OK) {
    for (int k = 0; k < n; ++k) printf("%s = %.17g\n", names[k], values[k]);
    ens_free(names);
    ens_free(values);
}
```

### `ens_simulate_member`

```c
int ens_simulate_member(ens_handle* h, int i,
                        int n_times, const double* times,
                        int n_species, const char** species,
                        double* out);
```

Simulates member `i` and writes `species` at `times` into `out`, which the caller allocates with `n_times x
n_species` doubles, row-major: `out[t * n_species + s]`. The simulation starts at the first data time from the
member's initial values, as fitness does, so `times` must be increasing and at or after the first data time; they
may go past the last data time, which gives a forecast. Simulate every member at the same times and read the spread
across members. `species` may name any species of the member, hidden ones included. `ENS_ERR_ARG` if `i` is out of
range, a species isn't in the member, the times are invalid, or the simulation fails (the message gives where).

## Configuration keys

Every key has a default, so a handle runs with no configuration. Set keys with `ens_set_*` or `ens_load_config`
before the first push.

| Key | Type | Default | Range | Meaning |
| --- | --- | --- | --- | --- |
| `ensemble.size` | int | 20 | >= 1 | Number of members *n* |
| `ensemble.max_failed_runs` | int | 100 | >= 0 | Abandoned runs before the handle stops with an error; 0 = no limit |
| `run.max_generations` | int | 10000 | >= 1 | Generation limit of a fresh run; at the limit the run restarts with the next attempt number |
| `run.resume_max_generations` | int | 10000 | >= 1 | Generation limit of a resumed run (after new data); default: `run.max_generations` |
| `run.max_rhs_evals` | int | 0 | >= 0 | Right-hand-side evaluations before a run is abandoned like at `run.max_generations`; 0 = no limit |
| `run.reduce` | bool | false |  | Prune each converged member: remove reactions and regulators while F stays below the threshold |
| `run.extra_generations` | int | 0 | >= 0 | Generations a run goes on after its best model first falls below the threshold, before it picks its member; 0 = stop at once |
| `population.size` | int | 50 | >= 2 | Models per run |
| `init.mode` | string | `random` | `random`, `seed` | `random` (random models from the library) or `seed` (the models given with `ens_add_seed_model`) |
| `init.reactions` | int | 6 | >= 1 | Reactions per model at random initialization |
| `init.observed_from_data` | bool | true |  | Observed species start at their first data value |
| `fitness.threshold` | double | 1 | > 0 | A member converges when F is below this |
| `fitness.kill_threshold` | double | 5 | > 0 | After new data, a member at or above this is discarded rather than resumed; must be >= `fitness.threshold` |
| `fitness.rel_sigma` | double | 0.1 | > 0 | Default sigma as a fraction of each species' largest \|value\| in the data |
| `fitness.complexity_weight` | double | 0.01 | >= 0 | Size penalty in selection only (F is reported without it) |
| `fitness.early_stop` | bool | false |  | Stop simulating a child once its partial F exceeds its parent's |
| `fitness.horizon` | double | 0 | >= 0 | A model must also simulate this far past the last data time, or it fails (F = +inf). Nothing past the data is scored. Set it to the forecast horizon so no member fails in a forecast; 0 = off. Since 1.2.0. A host that simulates the members with tighter tolerances should also set `integrator.rtol` and `integrator.atol` to its own |
| `selection.survival_fraction` | double | 0.3 | > 0, <= 1 | Fraction of each niche kept as parents |
| `selection.elites_per_niche` | int | 1 | >= 0 | Models copied unchanged per niche |
| `speciation.distance_threshold` | double | 1 | >= 0, <= 2 | Niche distance threshold (start value when `speciation.target_niches` > 0) |
| `speciation.stagnation_generations` | int | 50 | >= 1 | Generations without improvement before a niche gets no offspring |
| `speciation.target_niches` | int | 10 | >= 0 | Steer the distance threshold toward this many niches; 0 = fixed threshold |
| `speciation.threshold_step` | double | 0.05 | > 0, <= 2 | Step of that adjustment per generation |
| `mutate.structural.prob` | double | 0.3 | 0 to 1 | Probability an offspring gets a structural mutation |
| `mutate.param.per_param_prob` | double | 0.1 | 0 to 1 | Per-parameter mutation probability |
| `mutate.param.scale` | double | 0.1 | > 0 | Log-normal parameter step size |
| `mutate.curated_fraction` | double | 0.5 | 0 to 1 | Probability an added reaction is a curated process (when the library has any) |
| `mutate.new_hidden_species.prob` | double | 0.2 | 0 to 1 | Probability a role binds a new hidden species |
| `mutate.require_connected` | bool | true |  | Reject structures with a part not connected to an observed species |
| `mutate.add_reaction.weight` | double | 1 | >= 0 | Structural operator weight |
| `mutate.remove_reaction.weight` | double | 2 | >= 0 | Structural operator weight |
| `mutate.change_ratelaw.weight` | double | 1 | >= 0 | Structural operator weight |
| `mutate.add_regulator.weight` | double | 1 | >= 0 | Structural operator weight |
| `mutate.remove_regulator.weight` | double | 1 | >= 0 | Structural operator weight |
| `mutate.add_transport.weight` | double | 0.5 | >= 0 | Structural operator weight |
| `mutate.rebind.weight` | double | 1 | >= 0 | Structural operator weight: move one species of an anonymous reaction |
| `mutate.new_param.span` | double | 1 | >= 0 | New anonymous parameters start log-uniform within library value x 10^(+-span); 0 = whole bounds |
| `network.max_reactions` | int | 30 | >= 1 | Size limit |
| `network.max_hidden_species` | int | 5 | >= 0 | Size limit, total over all compartments |
| `data.t_start` | double | 0 |  | Requested start time (echoed by `ens_get_data_request`) |
| `data.t_end` | double | 0 | >= 0 | Requested end time; 0 = not set |
| `data.n_points` | int | 0 | >= 0 | Requested number of points; 0 = not set |
| `integrator.rtol` | double | 0.0001 | > 0 | CVODE relative tolerance |
| `integrator.atol` | double | 1e-07 | > 0 | CVODE absolute tolerance |
| `integrator.max_steps` | int | 5000 | >= 1 | Step limit per simulation |
| `integrator.max_rhs_evals` | int | 50000 | >= 0 | Right-hand-side evaluations per simulation before it fails; 0 = no limit |
| `rng.seed` | int | 1 |  | Master seed |
| `threads` | int | 0 | >= 0 | Worker threads (the cores EnsGen may use); 0 = all hardware threads |
| `log.level` | string | `warn` | `error`, `warn`, `info`, `debug` | Accepted for compatibility; this version writes no log |
| `log.file` | string | empty |  | Accepted for compatibility; this version writes no log |

Test only: `debug.push_at_generation` (int list, set as text with `ens_set_string`, e.g. `"100"`). With *k* values, the
runs start once *k* + 1 pushes are in, and push *j* + 1 takes effect at generation `value[j]` of each run, so a
streaming test is reproducible.

**Reproducibility.** With all data pushed before the run starts, the same seed and data give a bitwise-identical
ensemble on the same binary and platform, for any number of threads. Different compilers or platforms agree within
integrator tolerance, not bitwise.
