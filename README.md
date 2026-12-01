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
| M5 | Mutation operators and a single run | done |
| M6 | Speciation, full run, optional Levenberg–Marquardt | implemented; true-structure criterion open (see below) |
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
  the bounds. Curated entries need a value; without `// @bounds` they get value / 100 to value × 100.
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

## Mutation and a single run

Mutation follows spec section 7. Choices the spec leaves open:

- Species ids are `<entity>_<compartment>`. An observed species must end in `_<compartment>` for one of the
  compartments (any name is allowed when there is only one).
- An anonymous reaction binds species of one compartment; each role takes an existing species of that compartment
  or, with probability `mutate.new_hidden_species.prob` (or when none is free), a new hidden species `H<k>`.
  No species fills two roles of one reaction.
- A curated process adds the species it names that the model lacks, as hidden species.
- Transport templates are the anonymous entries whose roles are `<P>_a` (consumed) and `<P>_b` (produced):
  `A_TRANS` and `A_EXCH` in plbuild's library.
- A regulator's species is drawn from the reaction's compartment; its type comes from the modifier entry.
- Evolvable initial values (hidden species, and observed ones when `init.observed_from_data` is false) range
  over a span the caller gives the mutation context; ensemble runs will derive it from the data scale (M7).
- An operator that would duplicate a reaction's signature counts as having nothing to act on and is redrawn.

`run_single` runs one population (M5: truncation selection; M6 adds speciation, below). Random numbers come from
EnsGen's own xoshiro256** generator, seeded per run from (`rng.seed`, slot, attempt), so the same seed gives the
same run.

## Speciation and Levenberg-Marquardt (M6)

A run speciates its population by structural signature (spec section 7): a model joins the first niche whose
representative (carried over between generations) is within `speciation.distance_threshold`; offspring are shared
among niches in proportion to their mean 1/(1 + F); a niche that hasn't improved for
`speciation.stagnation_generations` gets no offspring unless it holds the run's best model; each niche keeps its
best `selection.elites_per_niche` unchanged and the run's best model always survives. With `lm.enabled`, every
offspring of a structural mutation gets up to `lm.max_iterations` Levenberg-Marquardt steps on its log parameters
(finite-difference Jacobian of the residuals, within bounds, kept only if F improves). When a run converges, the
member is the model below the threshold that selection prefers: with `fitness.complexity_weight` above 0, the
simplest one that fits.

**Changed default: `speciation.distance_threshold` is 0.7, not the spec's 0.3.** The distance of spec section 7,
|Sa △ Sb| / max(|Sa|, |Sb|), runs from 0 to 2 (2 when two models share no reaction), so at 0.3 one differing
reaction in a 6-reaction model (2/6 = 0.33) already splits a niche. In R1 runs the 100 models then fell into
50 to 70 niches, mostly of one model, and the elite of each took most of the population. R1 from random
initialization converged in 13 of 20 runs at 0.3 and 19 of 20 at 0.7.

### M6 acceptance runs

`evolve_trial` (built with the tests) runs the acceptance experiments. Data: every observed species at
t = 0, 1, ..., 20, no noise; library: plbuild's 16 templates; default configuration unless stated; Release build,
Intel Core i7-9700. Results on 2026-11-30:

| Experiment | Converged | True structure | True topology | Median generations | Median time |
| --- | --- | --- | --- | --- | --- |
| R1, random initialization | 19/20 | 0 | 2 | 305 | 8.7 s |
| R1, random initialization, LM on | 20/20 | 0 | 0 | 35 | 6.8 s |
| R1, LM on, `init.reactions` 2, `fitness.threshold` 0.001 | 20/20 | 2 | 5 | 241 | 24.8 s |
| R3, true structure with parameters x3 | 10/10 | 10 | 10 | 2 | 0.04 s |
| R3, true structure with parameters x3, LM on | 10/10 | 1 | 10 | 1 | 0.22 s |

"True structure" means the best model contains every reaction of the true model with the same template;
"true topology", the same consumed and produced species with any template.

Against the spec's M6 criteria:

- **R1 from random initialization, at least 18 of 20 converge:** met (19/20 with the defaults, 20/20 with LM).
- **...and the true structure appears among the converged members:** not met at `fitness.threshold` 1. With
  sigma = 10% of each species' maximum and data without noise, F < 1 accepts any model within about 10% of the
  data, and many structures get there before the true one: most often A -> B and A -> C in parallel, with a
  regulator or a reversible step. Runs stop at the first. With a threshold of 0.001 the true structure appears in
  2 of 20 members, the true topology in 5: even at 0.3% error, several structures built from these templates fit
  R1's data (a Michaelis-Menten step with a large Km behaves like a first-order one). This is a question of what
  the test should demand, not of the search: see the open questions.
- **R2 within 20 s per member:** not run; R2 isn't defined yet.
- **Niche counts and stagnation:** unit tests pass.
- **LM on and off, R1 and R3 converge:** yes, with the numbers above (R3 from a perturbed true structure).

Open questions for the spec: the noise level and threshold the R1 test should use; whether "true structure" means
the same templates or the same topology; what R2 is.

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
