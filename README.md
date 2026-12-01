# EnsGen

EnsGen is an evolutionary ensemble generator: a C++17 library with a C API that evolves an ensemble of ODE models
fitted to time-series data. It builds models from a process library, a file of reaction processes made by
[plbuild](https://github.com/INFLECT-Praenora/plbuild). EnsGen depends only on that file, not on plbuild itself.

The specification is `EnsGen Evolutionary Ensemble Generator Library — Specification.md` in
[INFLECT-Praenora/EnsembleEvolutionary_Spec](https://github.com/INFLECT-Praenora/EnsembleEvolutionary_Spec). The spec
changes as we learn what works.

## Status

| Milestone | Content | State |
| --- | --- | --- |
| M0 | Project skeleton, CI, configuration store, C API stubs | done |
| M1 | Expression compiler and model data structure | done |
| M2 | Process-library parser | done |
| M3 | ODE engine (CVODE), Antimony export | done |
| M4 | Data store and fitness | done |
| M5 | Mutation operators and a single run | not started |
| M6 | Speciation, full run, optional Levenberg–Marquardt | not started |
| M7 | Ensemble manager and threading | not started |
| M8 | Streaming data and the two-threshold lifecycle | not started |
| M9 | Test harness, reference problems, forecast evaluation | not started |
| M10 | Integration release and WebAssembly build | not started |

API functions of later milestones exist already and return `ENS_ERR_STATE` with a message naming the milestone.

## Process library

EnsGen has no built-in processes: everything comes from a library file loaded with `ens_load_process_library`
(or `ens_load_process_library_string`), normally the `curated.ant` that plbuild writes. The format is the
restricted Antimony of spec section 5. Comment lines (`// ...`) may appear anywhere; `// @...` lines are directives.

- An entry starts with `// @process <id>`, has a `// @kind curated|anonymous|modifier` line and exactly one reaction.
- In a rate law, a name with a value (`k = 0.3`) or a `// @bounds` line is a parameter. Every other name is a
  species: in a curated entry it must be placed in a compartment (`X_cell in cell`); in an anonymous or modifier
  entry it is a placeholder bound when the process is inserted. Species that are neither consumed nor produced
  influence the rate only (a catalyst such as `IGFR_active_cell`, or `Y` in `A_KILL`).
- Anonymous and modifier entries need `// @bounds` for every parameter; a missing value starts log-uniform within
  the bounds. Curated entries need a value; without `// @bounds` they get value / 100 to value � 100.
- A modifier's type comes from its expression: just the species is linear; increasing in the species is
  activation, decreasing is inhibition.
- A file is loaded all or nothing. Errors give the file and line (`curated.ant:196: ...`), and the column for rate
  laws. Process ids must be unique across all loaded files.

Because a parameter is recognised only by its value or bounds, a template parameter written with neither becomes a
placeholder species. plbuild always writes both.

`tests/crosscheck/check_library_tellurium.py` checks that every entry also loads in Tellurium (needs
`pip install tellurium`):

```
python tests/crosscheck/check_library_tellurium.py tests/data/*.ant
```

## ODE engine and model export

The right-hand side follows spec section 6: each reaction's rate is a concentration per time in its compartment
(the compartment of its first consumed species, else its first produced one), converted to an amount with that
compartment's volume and back to a concentration with each species' volume. CVODE integrates it (BDF, dense
solver, CVODE's own difference-quotient Jacobian). Each worker keeps one CVODE instance and reuses it; a simulation
fails (fitness +inf) on a CVODE error, more than `integrator.max_steps` steps, NaN or Inf, or a concentration
below -10 x `integrator.atol`, checked at every step and output time.

Each model exports as Antimony that loads in Tellurium (spec section 12). Rate laws are written in amount per time:
the volume factor appears where the compartment volume isn't 1 or the reaction crosses compartments, and
multipliers are written inline. `// @...` comments carry what Antimony can't (origin, provenance, multipliers,
bounds, observed or hidden), so an export reads back into the same model; export, read and export again gives the
same text. Example: [`tests/data/models/r3_two_compartments.ant`](tests/data/models/r3_two_compartments.ant).

`tests/crosscheck/check_models_roadrunner.py` compares EnsGen's trajectories of the test models with
libRoadRunner running their exports (needs `pip install tellurium`; `ensgen_sim` is built with the tests):

```
python tests/crosscheck/check_models_roadrunner.py build/bin/Debug/ensgen_sim tests/data/models/*.ant
```

The test models stand in for the spec's reference problems R1, R3 and R5, which aren't defined in detail yet,
plus BIOMD0000000427 and a model using every other template form. R2 and R4 are still to come.

## Data and fitness

Set the observed species with `ens_set_observed_species`, then push data with `ens_push_data`. Each push makes a
new, immutable data version (spec section 8):

- A point at a new time is appended; a point at an existing time replaces that species' value (and sigma).
- A point marked missing gives no value, so it leaves an existing value in place.
- A time repeated within one push: the later row wins. Every push increments the data version, even an identical one.
- Unknown species, repeated species, wrong array sizes, non-finite times or values (unless marked missing), and
  sigma that isn't positive are rejected; the store is then unchanged.

Fitness F (spec section 7) is the mean squared normalized residual over the non-missing points. Where the data give
no sigma, sigma = `fitness.rel_sigma` x the species' largest |value|, or `fitness.rel_sigma` itself if the species is
0 throughout. A simulation starts at the first data time; with `init.observed_from_data`, each observed species
starts at its value there (its model value if that point is missing). F is +inf if the simulation fails or the
model lacks an observed species.

The first push will start the run (CONFIGURING to RUNNING) once the ensemble manager exists (M7).

## Performance baseline (M1)

`bench_rates` times one evaluation of every reaction rate, which the ODE right-hand side does on each call. The
spec names R2 ("~8-species model from the existing evolver's benchmark") for this, but that model isn't defined
yet, so the benchmark uses BIOMD0000000427 (21 species, 22 reactions, 258 bytecode instructions) instead.

| Date | Machine | Build | All 22 rates | Per reaction |
| --- | --- | --- | --- | --- |
| 2026-11-30 | Intel Core i7-9700, Windows, MSVC 2022 | Release | 645 ns | 29 ns |

Most of the time goes to `pow`: 427's Hill-type rate laws raise species to a parameter exponent.

## Build and test

Needs CMake 3.20 or later and a C++17 compiler (GCC, Clang or MSVC 2022). SUNDIALS 5.7.0 (CVODE) and the test
framework (doctest) are downloaded at configure time and checked against their SHA-256; to use an installed
SUNDIALS 5.x instead, pass `-DSUNDIALS_DIR=<install>/lib/cmake/sundials`.

```
cmake -S . -B build
cmake --build build --config Debug
ctest --test-dir build -C Debug --output-on-failure
```

The build makes a shared library, a static library (used by the unit tests) and the tests. `-DENSGEN_WERROR=ON`
treats warnings as errors, as CI does.

WebAssembly, with the Emscripten SDK active:

```
emcmake cmake -S . -B build-wasm
cmake --build build-wasm
ctest --test-dir build-wasm --output-on-failure
```

## Configuration

Every setting is a named key with a default (spec section 9), so a handle runs with no configuration. Set keys with
`ens_set_int`, `ens_set_double`, `ens_set_bool` and `ens_set_string`, or load a file with `ens_load_config`:

```
# EnsGen configuration
ensemble.size = 20
fitness.threshold = 1.0      # a comment can follow a value
lm.enabled = false
log.file = "run#1.log"       # quote a string that contains '#'
```

- An unknown key, a value of the wrong type or a value out of range returns `ENS_ERR_ARG`, and the message names
  the key. In a file the message also gives the file name and line number.
- A file is loaded all or nothing: if any line is wrong, no setting changes.
- `fitness.kill_threshold >= fitness.threshold` and `data.t_end > data.t_start` are checked after a file loads and
  when a run starts, not on each set, so keys can be set in any order.
- `debug.push_at_generation` (test only) is a list of integers, set as text: `ens_set_string(h, key, "10,20")`.

## License

MIT
