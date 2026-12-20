# EnsGen

EnsGen is an evolutionary ensemble generator: a C++17 library with a C API that evolves an ensemble of ODE models
fitted to time-series data. It builds models from a process library, a file of reaction processes made by
[plbuild](https://github.com/INFLECT-Praenora/plbuild). EnsGen depends only on that file, not on plbuild itself.

**What EnsGen can fit.** The models are continuous ODEs built from the library's processes, with no events or
discontinuities. Data made by a model with events, such as a reset when a species falls below a level, has jumps that
no member can follow: no member converges, and the ensemble stops after `ensemble.max_failed_runs` failed runs (100 by
default; 0 never stops). To fit such data, remove the events from the model that generates it. (Found when
integrating with [praenora-prototype-2701](https://github.com/INFLECT-Praenora/praenora-prototype-2701), its finding 9.)

**Using EnsGen from a program:** see [docs/api.md](docs/api.md), the C API reference, and
[examples/host.c](examples/host.c), an example host program.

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
| M6 | Speciation, full run (the spec's optional Levenberg–Marquardt dropped 2026-12-03) | done: R2 throughput confirmed on the reference machine on 2026-12-17, 19.8 and 18.2 s per usable model on the two seed sets, 48/48 converged (target 20 s; see below) |
| M7 | Ensemble manager and threading | done except the 10x scaling on 16 cores, which needs a 16-core machine (the i7-9700 has 8); ThreadSanitizer and AddressSanitizer pass in CI since 2026-12-17 |
| M8 | Streaming data and the two-threshold lifecycle | done; ThreadSanitizer passes on the streaming tests in CI (2026-12-17) |
| M9 | Test harness, reference problems, forecast evaluation | done: harness done and R1-R5 run, each reproduced exactly with `--repeat 2`; R1 and R3 calibration met (R3 0.79 over 20 repeats, 2026-12-19; see below) |
| M10 | Integration release and WebAssembly build | done: install with CMake package, API reference, example host, release workflow; CI passes on all jobs including Emscripten; [v1.0.0](https://github.com/INFLECT-Praenora/ensgen/releases/tag/v1.0.0) released 2026-12-19 |

Every API function is implemented.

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

**Not in the spec: `integrator.max_rhs_evals`** (default 50000, 10 x `integrator.max_steps`). A simulation also fails
once it has evaluated the right-hand side this often, difference-quotient Jacobians included; the check is in the
right-hand-side callback, so it stops CVODE in the middle of a step. A step limit alone doesn't bound the work: on a
stiff model one CVode call was seen running for hours (see "Runaway runs" below). Successful simulations in the R2
runs used at most about 18000 evaluations, typically 150-350.

Each model exports as Antimony that loads in Tellurium (spec section 12). A run's member carries the initial values
fitness simulated it with: with `init.observed_from_data`, each observed species' initial value is its value at the
first data time (fixed 2026-12-16; before, the export kept the model's own initial value, which fitness never used,
so re-simulating an export, e.g. in sim-core, didn't reproduce the fitted curves). Simulation starts at the first data
time; `ExportInfo::start_time` writes it into the header (`simulate from t = ...`) for data that don't start at 0. Rate laws are written in amount per time:
the volume factor appears where the compartment volume isn't 1 or the reaction crosses compartments, and
multipliers are written inline. `// @...` comments carry what Antimony can't (origin, provenance, multipliers,
bounds, observed or hidden), so an export reads back into the same model; export, read and export again gives the
same text. Example: [`tests/data/models/r3_two_compartments.ant`](tests/data/models/r3_two_compartments.ant).

`tests/crosscheck/check_models_roadrunner.py` compares EnsGen's trajectories of the test models with
libRoadRunner running their exports (needs `pip install tellurium`; `ensgen_sim` is built with the tests):

```
python tests/crosscheck/check_models_roadrunner.py build/bin/Debug/ensgen_sim tests/data/models/*.ant
```

The test models stand in for the spec's reference problems R1-R5, which aren't defined in detail yet, plus
BIOMD0000000427 and a model using every other template form. R2 is `r2_pathway.ant` (PI, 2026-12-01); R4 is
`r4_cascade.ant`, built only from the hand-made curated library `tests/data/r4_curated.ant` (below).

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

The first push starts the run (CONFIGURING to RUNNING; see Ensemble manager).

## Mutation and a single run

Mutation follows spec section 7. Choices the spec leaves open:

- Random initialization puts every observed species in a reaction first, which may take more than `init.reactions`
  reactions; `init.reactions` is then only the number to fill up to. If an observed species can't be put in a
  reaction (covering them all would take more than `network.max_reactions`, or no library process fits it), random
  initialization is an error naming the species, rather than a model where it stays constant.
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
  over a span the caller gives the mutation context; the ensemble uses 1e-3 to 1e3 times the largest |value| in the
  data, as `evolve_trial` does.
- An operator that would duplicate a reaction's signature counts as having nothing to act on and is redrawn.
- **Not in the spec: no free-floating subnetworks** (`mutate.require_connected`, default on; agreed with Lucian Smith,
  2026-12). Reactions link species into connected subnetworks: every species a reaction involves counts, consumed,
  produced, species that appear only in its rate law (catalysts, modifiers) and its regulators' species. Every
  subnetwork must contain an observed species: a part with none can't affect any prediction. A structural change
  (adding, removing, rebinding a reaction, ...) that leaves such a part is redrawn, e.g. an anonymous H1 -> H2 with
  both species new, or removing MEK -> H1 while H1 -> H2 remains. The rule is per network, not per reaction:
  H1 -> H2 is fine once H1 is linked elsewhere (MEK -> H1), so steps among unmeasured species only (an enzyme made
  inactive and activated, catalysing an observed A -> B) stay possible. A template with n placeholders can bind up
  to n - 1 new hidden species, never all n. A seed model's parts without an observed species are pruned when it is
  loaded (`prune_unanchored` in `prepare_seed`), so every model in a run is connected. Connectivity is to observed
  species, not to named entities a curated process brings in: an unobserved entity can't affect a prediction either.
- **Not in the spec: rebind** (`mutate.rebind.weight`, default 1). Moves one species of an anonymous reaction to
  another species of the same compartment (or to a new hidden species), keeping the template and the parameter
  values. It turns a wrong link such as S1 -> S4 into S1 -> S2 in one step, where the spec's operators need a
  removal and an addition with fresh parameters.
- **Not in the spec: `mutate.new_param.span`** (default 1). A new anonymous reaction's parameters start log-uniform
  within the library value x 10^(+-span) (plbuild writes 1 for every template parameter), clamped to the bounds;
  0 gives the spec's log-uniform over the whole bounds (1e-6 to 1e7), where most new reactions are far too fast or
  too slow to help.

`run_single` runs one population (M5: truncation selection; M6 adds speciation, below). Random numbers come from
EnsGen's own xoshiro256** generator, seeded per run from (`rng.seed`, slot, attempt), so the same seed gives the
same run.

## Speciation (M6)

A run speciates its population by structural signature (spec section 7): a model joins the first niche whose
representative (carried over between generations) is within `speciation.distance_threshold`; offspring are shared
among niches in proportion to their mean 1/(1 + F/`fitness.threshold`) (the spec's 1/(1 + F) at the default
threshold 1; see below); a niche that hasn't improved for
`speciation.stagnation_generations` gets no offspring unless it holds the run's best model; each niche keeps its
best `selection.elites_per_niche` unchanged and the run's best model always survives. Parameters are tuned only by
mutation and selection: EnsGen is a pure genetic algorithm. The spec's optional Levenberg-Marquardt step was a
mistake in the spec (PI, 2026-12-03); it was implemented in M6 and removed. When a run converges, the
member is the model below the threshold that selection prefers: with `fitness.complexity_weight` above 0, the
simplest one that fits.

**Offspring weight relative to the threshold.** With the spec's 1/(1 + F), every niche with F well below 1 gets
nearly the same share, so once models are close to fitting there is almost no selection between niches; at
`fitness.threshold` 0.01 that is the whole end of the run. Dividing F by the threshold measures it against what
counts as usable, and is the same as the spec at threshold 1.

**Optional early stop (`fitness.early_stop`, off by default).** Stops simulating a child once its partial F
exceeds the F at the parent cut. Generations are about 3 times faster, but R2 converged in 0 of 12 runs with it
(8 of 12 without), so it stays off.

**Forecast check (`fitness.horizon`, off by default; 2026-12-19).** A model must also simulate that far past the
last data time, or its F is +inf; nothing past the data is scored. Without it, a member can fit the data and fail
in a forecast. In the Praenora demo, 6 of 100 members fitted t = 0 to 20 but failed past t = 23 in libRoadRunner:
a hidden species decayed to about 0, dipped slightly negative, and a Hill term with a non-integer exponent of it
became undefined. On the demo's viral model (100 members, `fitness.rel_sigma` 0.03, forecasts to t = 30), with
`fitness.horizon` 10, all 100 members simulate to t = 30 in libRoadRunner (1 fails at 0), and the run takes 104 s
instead of 83 s. A host that forecasts should set it to its forecast horizon.

The check runs with EnsGen's own solver tolerances (`integrator.rtol` 1e-4, `integrator.atol` 1e-7 by default). A
host that simulates the members again with tighter tolerances should give EnsGen the same ones: a very stiff
member can pass at EnsGen's and fail at the host's. In the Praenora prototype, whose sim-core simulates with
libRoadRunner at rtol 1e-6 and atol 1e-10, `fitness.horizon` alone left 1 of 100 members failing there (at
t = 0.35, a reaction rate of about 1e7 at the start); with sim-core's tolerances as well, all 100 ran, in about 97 s
a run instead of 60 s.

**Changed default: `speciation.distance_threshold` was raised from the spec's 0.3 to 0.7 in M6, then to 1.0 for
R2 (below).** The distance of spec section 7,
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
| R3 (old model, see 2026-12-12), true structure with parameters x3 | 10/10 | 10 | 10 | 2 | 0.04 s |
| R3, true structure with parameters x3, LM on | 10/10 | 1 | 10 | 1 | 0.22 s |

"True structure" means the best model contains every reaction of the true model with the same template;
"true topology", the same consumed and produced species with any template.

Against the spec's M6 criteria:

- **R1 from random initialization, at least 18 of 20 converge:** met (19/20 with the defaults, 20/20 with LM).
- **...and the true structure appears among the converged members:** changed with the PI on 2026-12-01 to "with
  `fitness.threshold` 0.001, the true topology is the best model in at least 1 of 20 runs". Met (5/20). The
  original wording can't be met with R1's data, for this reason: at `fitness.threshold` 1, with
  sigma = 10% of each species' maximum and data without noise, F < 1 accepts models whose error averages about
  10%; since F is a mean over all points, single points can be much further off (up to 61% in these runs). Many
  structures get there before the true one, often with hidden species, and runs stop at the first. With a threshold
  of 0.001 the true structure appears in 2 of 20 members, the true topology in 5. Several of the others fit R1's
  data to F ~ 1e-9 (largest error < 0.01%) with two or three reactions, e.g. A <-> B plus A -> C activated by B:
  these templates can build several structures that this data can't tell apart (a Michaelis-Menten step with a
  large Km behaves like a first-order one). The limit is in the data, not in the search.
- **R2 within 20 s per member:** not met. R2 is now `tests/data/models/r2_pathway.ant`, an eight-step pathway
  S1 -> ... -> S8 -> (cleared) with all eight species observed (the spec's R2 was never identified; the PI agreed
  on 2026-12-01 that any ~8-step pathway will do). Results on 2026-12-01, same setup as above:

  | Experiment | Converged | True topology | Median generations | Median time |
  | --- | --- | --- | --- | --- |
  | R2, random initialization | 0/10 | 0 | (best F 4.3-8.7 after 2000) | 53-93 s per failed run |
  | R2, random initialization, LM on | 5/10 | 0 | 1742 | 3855 s |
  | R2, true structure with parameters x3 | 5/5 | 5 | 19 | 0.4 s |

  Simulation and parameter fitting are fast (about 40 ms per generation without LM; 0.4 s from the true
  structure). The structure search is what fails: from random models it doesn't reach F < 1 within 2000
  generations, and the models grow to 12-24 reactions. LM helps convergence but costs about 0.3 s per call.
- **Niche counts and stagnation:** unit tests pass.
- **LM on and off, R1 and R3 converge:** dropped with LM (see below). Without LM both converge, with the numbers
  above (R3 from a perturbed true structure).

**No LM (2026-12-03):** the PI said the spec's Levenberg–Marquardt step is an error and EnsGen should be a pure
genetic algorithm, so the LM code and the `lm.enabled` and `lm.max_iterations` keys were removed. The "LM on" rows
above were measured before that and are kept for the record; R2 has to converge without LM. The spec's "LM on and
off" criterion no longer applies.

**Evaluation metric (2026-12-03):** performance is judged by throughput, the number of usable (converged) models
per minute of run time with failed runs included, as in the PI's earlier evolver
([hsauro/ModelEvolver](https://github.com/hsauro/ModelEvolver)). This replaces R2's "median ≤ 20 s per converged
member". **Target: one usable model every 20 s** in wall-clock time, using 75% of the machine's cores
(6 of 8 on the i7-9700, so 120 s per usable model per core).
`evolve_trial` runs one member at a time, so it prints throughput per core; the machine figure needs parallel
members (M7). Baseline on 2026-12-03 (pure GA, defaults, one thread, i7-9700):
R1 2.95 usable models per minute (19 of 20 runs, 387 s in all, 20 s per usable model); R2 0 (0 of 10 runs, 804 s).

**Noise-free test set (2026-12-03):** the first tests use data without noise, with σ = 1 for every point and
`fitness.threshold` 0.01, so a usable model's root-mean-square error is below 0.1 in the data's units. These are
`evolve_trial`'s defaults (`--sigma 0` gives 10% of each species' maximum). Baseline, pure GA, one thread:
R1 0.51 usable models per minute (7 of 20 runs, 118 s per usable model); R2 0 (0 of 10 runs in 687 s, best
F 0.25-0.47: S1 is fitted, S3-S7 are not).

**R2 with a pure GA (2026-12-07).** From the true structure with every parameter x10, parameter mutation alone
fits R2 in about 1 s (5 of 5 runs), so parameter fitting was never the problem; the structure search was. These
changes, all mutation and selection only, made it converge (each tested on 5 runs against the one before). All of
them are now the library defaults; `evolve_trial` only adds σ = 1 and `fitness.threshold` 0.01:

| Change | Spec / old default | Now |
| --- | --- | --- |
| Offspring weight | 1/(1 + F) | 1/(1 + F/threshold) |
| New anonymous parameters | log-uniform 1e-6 to 1e7 | log-uniform 0.1 to 10 (`mutate.new_param.span` 1) |
| `mutate.structural.prob` | 0.1 | 0.3 |
| Rebind operator (`mutate.rebind.weight`) | none | 1 |
| `mutate.remove_reaction.weight` | 1 | 2 |
| `mutate.param.per_param_prob` | 0.3 | 0.1 |
| `fitness.complexity_weight` | 0 | 0.01 |
| `speciation.distance_threshold` | 0.3 (0.7 in M6) | 1.0 (start value since `speciation.target_niches` 10, 2026-12-12) |
| `population.size` | 100 | 50 |
| `integrator.rtol`, `atol` | 1e-6, 1e-9 | 1e-4, 1e-7 |
| `run.max_generations` | 2000 | 10000 |
| `mutate.param.scale` | 0.2 | 0.1 (2026-12-17, below) |

Result, 6 processes at once (6 of 8 cores, as in the target), 4 runs each, σ = 1, threshold 0.01. Run times are
measured with all 6 processes busy; "per usable model on 6 cores" is the summed run time / usable models / 6, what
M7's parallel members should give in wall-clock time:

| Test | Converged | Summed run time | Per usable model on 6 cores |
| --- | --- | --- | --- |
| R1 | 23/24 | 674 s | 4.9 s |
| R2 | 21/24 | 3340 s | **26.5 s** (target 20 s) |

R2 runs converge after 2300-9300 generations (median about 5000). Giving up on a run early and starting a new
one, as ModelEvolver does, doesn't help here: computed from the same runs, a limit of 4000 generations gives 85 s
per usable model, 6000 gives 30.5 s, 10000 gives 26.5 s.

**The models found are not the true structure.** None of the 21 converged R2 models has the true topology: they
have 10-18 reactions and usually hidden species. Noise-free data on all eight species still leaves enough freedom
for other structures to fit within an RMS error of 0.1. They are usable by the current definition (F below the
threshold); whether that is what the PI wants is an open question.

**R3 and R5 from random initialization (2026-12-10).** Same setup (defaults, σ = 1, threshold 0.01, 6 processes
at once), 6 runs each. Both were only tested from a perturbed true structure before.

| Test | Converged | Summed run time | Per usable model on 6 cores | True topology |
| --- | --- | --- | --- | --- |
| R3 (two compartments, transport, 2 hidden species) | 6/6 | 35 s | 1.0 s | 0/6 |
| R5 (saturating and regulated kinetics, 2 hidden species) | 6/6 | 21 s | 0.6 s | 0/6 |

Converged models have 4-9 reactions. With two hidden species in each, data on the observed species alone allows
other structures within the threshold. (Corrected 2026-12-12, below: for R3 the true structure couldn't be found at
all, and "true topology" never matched hidden species by name.)

**Checks of R1-R5 (2026-12-12).** Defaults, σ = 1, 6 processes at once, 24 runs each unless stated.

- **`evolve_trial` matched hidden species by id**, but EnsGen names new hidden species `H<k>`, so a true model with
  hidden species other than transport copies (R3's Rec, R5's E and I) could never count as recovered. Structure and
  topology now try every renaming of the model's hidden species to the truth's (same compartment). R5 recounted:
  24/24 converged, true topology still 0/24, so its conclusion stands.
- **R1 criterion without LM.** The 5/20 above was with LM on, which no longer counts. At `fitness.threshold` 0.001,
  pure GA: 19/24 converged, true topology in 8, true structure in 2. Criterion (true topology in at least 1 of 20)
  met.
- **R3 model changed** (`tests/data/models/r3_two_compartments.ant`). The old one couldn't serve as a structure
  test: (1) its exchange reaction Cyt_tissue -> Rec_tissue joins two different entities, which EnsGen never
  generates (exchange and transport templates only join copies of one entity in two compartments); (2) the drug's
  activation of Cyt synthesis (K = 1.5) sat at 0.997-0.999 from t = 2 on, so constant synthesis fitted as well
  (F = 1.3e-4 from the exact truth, and the complexity penalty dropped the regulator at generation 0). Now: one
  hidden species as in the spec (Drug_tissue), Rec and the exchange removed, K = 30 (activation 0.45-0.72 over the
  data, Cyt rises then falls). From the exact truth the true structure is kept (4/4).

  | New R3 | Converged | Per usable model on 6 cores | Median generations | Median reactions | True topology |
  | --- | --- | --- | --- | --- | --- |
  | threshold 0.01 | 24/24 | 3.9 s | 850 | 7 | 0 |
  | threshold 0.001 | 17/24 | 17.2 s | 3733 | 8 | 0 |

  With two observed species, models of 7-12 reactions and up to five hidden species fit as well; from the truth with
  parameters x3 the search also drifts to such models (or replaces Cyt degradation by transport to an unobserved
  Cyt_blood, which is equivalent). So R3 now fails structure recovery for the same reason as R2 and R5 (extra
  reactions and look-alike structures), not because of the test model.
- **Model reduction (`run.reduce`, off by default; not in the spec).** As in ModelEvolver, the converged member is
  pruned: each round removes the one reaction or regulator whose removal gives the lowest F, as long as F stays below
  `fitness.threshold` and nothing is cut off from the observed species; parameters are not refitted. Same seeds as
  the runs above, so evolution is identical and only the pruning differs (24 runs each):

  | Test | Models pruned | Mean reactions before / after | Per usable model on 6 cores (without / with) | True topology |
  | --- | --- | --- | --- | --- |
  | R1 | 0/24 | 5.5 / 5.5 | 3.0 / 3.1 s | 7 / 7 |
  | R2 | 2/24 | 13.8 / 13.7 | 22.2 / 22.8 s | 0 / 0 |
  | R3 (new) | 7/24 | 8.3 / 8.0 | 3.9 / 3.9 s | 0 / 0 |
  | R5 | 1/24 | 5.8 / 5.8 | 0.3 / 0.3 s | 0 / 0 |

  It barely removes anything: runs stop as soon as F drops below the threshold, so the member sits just under it
  (F about 0.009 against 0.01), and without refitting the parameters almost any removal pushes F over. Removals
  that cost nothing are already taken out during the run by the complexity penalty. The extra reactions are ones
  the fit uses with the current parameters, so pruning would need the parameters refitted after each removal.

**R4, curated library only (2026-12-10).** `tests/data/r4_curated.ant` is a hand-made library in plbuild's
curated.ant format with no templates: twelve curated processes for a three-tier cascade R -> K -> T in one
compartment (activation and inactivation of R, phosphorylation and dephosphorylation of K and T, plus six
alternatives the true model doesn't use: a bypass from Ra to T, K autophosphorylation, Ra internalization, feedback
from Tp to Ra, Tp degradation, R synthesis). The true model `tests/data/models/r4_cascade.ant` uses six of them with
parameters off from the library values by factors of 1.5 to 5; all six species are observed.
`evolve_trial ... r4_cascade.ant N --library r4_curated.ant` runs it (`--templates` adds the 16 templates).
24 runs each, 6 processes at once:

| Library | `speciation.distance_threshold` | Converged | Per usable model on 6 cores | True structure | True topology | Mean niches |
| --- | --- | --- | --- | --- | --- | --- |
| curated only | 1.0 (default) | 9/24 | 9.4 s | 0 | 5 | 1-2 |
| curated only | 0.5 | 18/24 | 2.8 s | 1 | 11 | 2-8 |
| curated only | 0.3 | 23/24 | 1.3 s | 3 | 7 | 8-15 |
| curated + 16 templates | 1.0 (default) | 24/24 | 1.2 s | 0 | 3 | |

From the true structure with every parameter x3 it converges in 0.6 s with the true structure. The failures at
the default distance are one-niche populations stuck at F 0.02-0.14 on a wrong variant (e.g. feedback in place of
receptor inactivation and no K dephosphorylation), which needs several processes swapped at once. With a small
curated library models differ by one or two reactions (distance 2/6 = 0.33), so at 1.0 every model shares one
niche and speciation stops protecting alternatives; the default 1.0 was chosen for R2's anonymous reactions,
where models differ much more. A good threshold depends on how far apart models are, so a single default doesn't
suit both. Converged models often use a look-alike process, most often the bypass Ra -> T in place of Kp -> T,
which fits the data within the threshold.

**Adaptive distance threshold (2026-12-12; `speciation.target_niches`, now 10 by default; not in the spec).** Each
generation the threshold moves by `speciation.threshold_step` (0.05) toward the target niche count, starting from
`speciation.distance_threshold` and kept within [step, 2]. Same setup as above (6 processes at once, σ = 1,
threshold 0.01), 24 runs each (`--seed` 1000, 2000, ..., 6000, 4 runs per process; R2 adds 1500, ..., 6500 for 48); "fixed" is the old default 1.0:

| Test | Fixed 1.0: converged, per usable model on 6 cores | Target 10 | Mean threshold with target 10 | True topology fixed / 10 |
| --- | --- | --- | --- | --- |
| R1 | 24/24, 2.3 s | 24/24, 1.2 s | 0.88 | 2 / 7 |
| R2 (48 runs) | 43/48, 28.8 s | 43/48, 26.5 s | 0.67 | 0 / 0 |
| R3 | 23/24, 3.3 s | 24/24, 1.9 s | 0.76 | 0 / 0 |
| R4, curated only | 8/24, 11.4 s | 23/24, 1.5 s | 0.25 | 3 / 2 |
| R4, curated + templates | 24/24, 1.6 s | 24/24, 1.4 s | 0.85 | 1 / 2 |
| R5 | 24/24, 0.4 s | 24/24, 0.2 s | 0.97 | 0 / 0 |

For R4 (curated only) the adaptive threshold matches the hand-picked fixed 0.3 (23/24, 1.4 s), so one default now
suits both R2 and small curated libraries. A target of 5 niches did as well on R4 (23/24, 1.6 s) but worse on R2
(21/24, 40.7 s on the first seed set); 15 gave R2 27.9 s (24 runs). On R2 the gain is within run-to-run noise: the
two seed sets of 24 gave 32.5 / 25.2 s fixed and 23.7 / 29.6 s with target 10.
**R2 is further from 20 s than the 22-26 s above:** those were single sets of 24 runs; over 48 runs on new seeds the
old default gives 28.8 s, so a set of 24 can be off by several seconds either way.

**Parameter step `mutate.param.scale` 0.1 (2026-12-15 to 12-17).** Traces of R2 showed the best F falling slowly
and steadily over thousands of generations, so parameter tuning, not structure, limited speed. Same setup as above
(6 processes, 24 runs per seed set, sigma 1, threshold 0.01), i7-9700:

| `mutate.param.scale` | R2, seeds 1000...6000 | R2, seeds 1500...6500 |
| --- | --- | --- |
| 0.2 (old default) | 23.3 s, 22/24 | 28.9 s, 21/24 |
| 0.1 | 19.5 s, 24/24 | 17.9 s, 24/24 |
| 0.05 | 17.7 s, 24/24 | 22.5 s, 23/24 |

Only 0.1 was under 20 s on both seed sets, so it is now the default. A check on another machine (2026-12-17, 24 runs
each, run times inflated by builds running alongside, so only convergence is comparable) showed no regression at 0.1:
R1 23/24, R3 24/24, R4 curated only 24/24, R4 curated + templates 24/24, R5 24/24 (0.2: R1 24/24, R3 24/24, R4 curated
only 23/24). **Re-measured with the final code (2026-12-17, i7-9700, MSVC 2022 Release, same setup):** R2 19.8 s per usable
model on seeds 1000...6000 and 18.2 s on 1500...6500, 24/24 converged in each, so the 20 s target is met. None of
the 48 has the true topology.

**Runaway runs (2026-12-16).** One R2 run (`--param-scale 0.025 --seed 5000`) used a core for 17.8 hours without
finishing. Stack samples showed a single CVode call that never returned: on a stiff model CVODE kept retrying the
step with Jacobian updates, so `integrator.max_steps` (counted per completed step) never fired. With
`integrator.max_rhs_evals` (above) the same run converges in 66 s. `run.max_rhs_evals` (default 0, off) also caps a
whole run's work and abandons it like `run.max_generations`, deterministically. `evolve_trial --trace N` prints the
mean steps and right-hand-side evaluations per simulation.

Open: R2 throughput on the reference machine with the final defaults; whether usable models should resemble the true
structure (R2-R5).
Settled with the PI: the R1 criterion and what R2 is (2026-12-01), no LM (2026-12-03).

## Ensemble manager (M7)

The first `ens_push_data` checks the configuration (library, compartments, observed species, seed models for
`init.mode = seed`, the cross-key checks) on a copy of the data store; on an error it returns `ENS_ERR_ARG` and
the handle stays in CONFIGURING with its data unchanged, so the host can fix the configuration and push again.
Otherwise the handle goes to RUNNING and the pool starts.

- **One pool, `threads` workers** (0 = all hardware threads), plus no scheduler thread: scheduling happens on the
  workers. A worker evaluates queued tasks first; when there are none it starts the run of a slot that needs one.
  A run's serial steps execute on the worker that runs it; each generation's evaluations go to the pool as one
  batch, and that worker evaluates tasks (its own run's or another's) until its batch is done. So at most
  `threads` threads are busy, at most `threads` runs are active, and once fewer runs remain than workers the idle
  workers evaluate for the remaining runs. Workers claim a batch's tasks with an atomic counter; the lock is taken
  once per batch, not per task.
- **Per worker:** one CVODE instance and its scratch space. Evaluation tasks use no random numbers and write their
  results by index, and each run's stream is seeded from (`rng.seed`, slot, attempt), so a batch-mode ensemble is
  bitwise identical for any thread count (tested for 1, 3 and 8 threads).
- **Restarts:** a run that ends at `run.max_generations` (or `run.max_rhs_evals`) without converging restarts in
  the same slot with the next attempt number and counts toward `ensemble.max_failed_runs`; reaching that limit
  (0 = no limit) stops the handle, and `ens_wait` returns `ENS_ERR_STATE` naming the reason. COMPLETE when every
  slot holds a converged member.
- **`ens_wait`** waits without holding the handle lock, so status and member calls keep working. It returns
  `ENS_OK` when COMPLETE, `ENS_TIMEOUT` on timeout and `ENS_ERR_STATE` (with the reason) if the handle stopped.
  `ens_wait(h, -1)` waits without a limit.
- **`ens_stop`** and **`ens_destroy`** set a stop flag that every run checks at its generation boundary, then join
  the workers; evaluations already queued finish first, so this takes at most about one generation.
- **Members:** `ens_get_member_count`, `ens_get_member_fitness`, `ens_export_member_antimony` (header with
  `rng.seed`, slot, attempt, data version, fitness and the start time) and `ens_simulate_member` (from the first
  data time and the member's initial values, at times at or after it) read a snapshot of the converged members in
  slot order.
- **WebAssembly without pthreads:** one worker, run on the caller's thread inside `ens_wait`.

### Streaming data (M8)

Every push after the first adds a data version (spec section 8):

- **Running runs** switch to the newest version at their next generation boundary and re-evaluate their whole
  population against it before going on.
- **Converged members** are re-scored on it. Below `fitness.threshold` the member is kept (its exported initial
  values move to the new data's first values). Between `fitness.threshold` and `fitness.kill_threshold` the slot is
  RESUMING: a run whose population is the member plus mutants of it, limited to `run.resume_max_generations`; if it
  hits that limit it is replaced by a fresh run, which doesn't count toward `ensemble.max_failed_runs`. At or above
  `fitness.kill_threshold` the member is discarded and a fresh run starts.
- **COMPLETE** only when every slot holds a member scored on the newest version and below the threshold there. A
  push after COMPLETE returns the handle to RUNNING; the workers stay alive until `ens_stop` or `ens_destroy`.
- **Run numbering:** every run in a slot, fresh or resumed, takes the next attempt number, so its random stream is
  (`rng.seed`, slot, attempt) and an exported member names the run that produced it and the data version it was
  last scored on.
- **Deterministic pushes** (`debug.push_at_generation`, test only): with n counts listed, the runs start only once
  n + 1 pushes are in, so when the host pushes doesn't matter. Each slot keeps its own clock (generations run in
  that slot); push k + 1 takes effect for it when its clock reaches the k-th count, and a member that converged
  earlier is re-scored as if its clock had reached that count. The ensemble is then identical for any thread
  count (tested with three versions, 1 and 4 threads). Pushes beyond the list take effect at once.

Tests (`tests/test_streaming.cpp`) use R1 with `fitness.threshold` 0.05 and new data in which A converts ten
times faster, so that every member leaves its band: kept, resumed and recovered, replaced, a resume that hits its
limit, a switch inside a running run, deterministic pushes, and pushes from a second host thread during the runs.
At the default threshold of 1, one member fitted both the old and the new data (F 0.67), since F < 1 allows an
average error of about 10% of each species' maximum.

**Scaling (2026-12-16).** `ensemble_bench <model> <library> <size> <threads>...` times one ensemble at several
thread counts and checks the members are identical. On this development machine (8 hardware threads) R1 with 64
members from random models took 30.6 s on 1 thread and 17.9 s on 8 (1.7x). That is the machine's limit, not the
pool's: 8 single-threaded processes run at the same time also took 4.7 times as long as one alone (1.7x the
throughput). The spec's 10x on 16 cores has to be measured on the reference machine.

**Sanitizers.** CI builds with Clang under ThreadSanitizer and under AddressSanitizer with UndefinedBehaviorSanitizer
(SUNDIALS included) and runs every test; the ensemble tests cover start, completion, restarts, the failed-run
limit, `ens_stop` and `ens_destroy` while runs are active. MinGW has neither sanitizer, so these run only in CI.
Both first ran on 2026-12-17 (before that, every Clang job stopped at a compile error; see M10) and pass.

## Test harness (M9)

`ensgen_harness SCENARIO [--out DIR] [--repeat N] [--threads N]` (`tests/harness/harness.cpp`; the scenario format
is described at the top of that file). It simulates the ground truth, adds seeded Gaussian noise, pushes the data
through the C API on the scenario's schedule (`@gen` pushes use `debug.push_at_generation`), waits, and writes
`<name>.report.json` (per-member fitness, structural overlap with the truth as Jaccard indices of structure and
topology with hidden species matched up to renaming, and forecast scores on the held-out points: 80% interval
coverage, PIT histogram, CRPS), `<name>.trajectories.csv` and `<name>.timings.json`. Timings are kept out of the
report, so `--repeat 2` checks that a rerun reproduces it exactly. `replicates = N` pools the scores over N noise
and run seeds. The ensemble is driven only through the C API; the harness links the static library because the
generator and the evaluator reuse the engine and the model parser (the spec says the shared library only).

Scenarios: `tests/scenarios/r1.scn` ... `r5.scn` (31 points on t = 0..30, 5% noise, the last 10 points held out,
pushes of points 0-10 and 11-20 @gen 100) and `smoke.scn`, which CTest runs on every build (`harness_smoke`).
`-DENSGEN_SCENARIOS=ON` registers R1-R5 as CTest tests (label `scenario`; minutes each).

The predictive distribution for a held-out observation is the members' trajectories, each with the known
observation noise; coverage counts how often the noisy observation falls in its 10-90% interval.

Results on 2026-12-16 (development machine, MinGW, 20 members per repeat):

| Scenario | Settings | Coverage 80% | Topology Jaccard | Notes |
| --- | --- | --- | --- | --- |
| R1 | defaults, 5 repeats | 0.87 | 0.21 | |
| R1 | `fitness.rel_sigma` 0.05, `fitness.threshold` 1.1, 5 repeats | 0.89 | 0.20 | now in `r1.scn` |
| R3 | defaults, 5 repeats | 0.51 | 0.09 | members flatten while Cyt falls |
| R3 | `rel_sigma` 0.05, threshold 1.5, 5 repeats | 0.46 | 0.09 | |
| R3 | `rel_sigma` 0.05, threshold 1.1, 2 repeats | 0.875 | | now in `r3.scn`; 5 repeats not finished |
| R4 | defaults, 5 repeats | 0.95 | 0.87 | |
| R5 | defaults, 5 repeats | 0.98 | 0.14 | one member's forecast blew up |
| R2 | defaults, 1 repeat, 10 members | | | 4.3 min; ran before failed forecasts were handled |

Findings: (1) at the default `fitness.rel_sigma` (10% of each species' maximum, twice the noise here) F < 1 accepts
members that miss R3's Cyt decline inside the fitted window, so the forecast is biased; with sigma matched to the
noise they follow it. (2) Noisy data of a species near zero can start negative; a negative first value now starts
the species at 0 instead of failing every simulation (`prepare_fitness`). (3) Some members blow up past the fitted
data; the evaluator counts them as failed forecasts and leaves them out of the predictive distribution.

**Every scenario with the committed `.scn` files (2026-12-17, i7-9700, Windows, MSVC 2022 Release,
`--repeat 2`).** All five reports were identical between the two runs. R2 has 1 repeat of 10 members; the others
have 5 repeats of 20 members.

| Scenario | Coverage 80% | Truth inside the members' spread | Topology Jaccard | Failed forecasts | Wall time per run |
| --- | --- | --- | --- | --- | --- |
| R1 | **0.88** (expected 0.7-0.9: met) | | 0.22 | 5 / 100 | 96 s |
| R2 | 0.75 | 0.11 | 0.06 | 0 / 10 | 60 s |
| R3 | **0.64** (expected 0.7-0.9: **not met**) | 0.38 | 0.10 | 2 / 100 | 110 s |
| R4 | 0.95 | 0.94 | 0.87 | 0 / 100 | 2.2 s |
| R5 | 0.99 | 1.00 | 0.13 | 0 / 100 | 6.4 s |

R4 and R5 cover more than 80%, so their intervals are too wide rather than too narrow. Their scenarios set no
expected range.

**R3 is not calibrated.** Coverage per repeat was 0.50, 0.80, 0.85, 0.75 and 0.30, and the PIT histogram piles up
at the low end (36, 29, 13, 11, 4, 4, 3, 0, 0, 0), so the members over-predict. Repeat 4 shows why. Its noise makes
Cyt look flat over t = 13-20 (observed 3.30, 3.19, 2.62, 2.86, 2.96, 2.90, 2.61, 2.65 against a true 3.06 falling
to 2.47). Every member follows that plateau and stays near 2.8 to t = 30, while the truth falls to 1.6, so none of
the 10 held-out Cyt points is covered. The cause is the stopping rule, not the noise alone. On the fitted points
the true model scores F = 0.67-1.01 in the five repeats, but the members score 1.07-1.10, just under the threshold
of 1.1. Each run stops at its first model below the threshold, and at convergence selection takes the simplest one
(`fitness.complexity_weight` 0.01). On R3 that is a model that levels off. Better-fitting models that keep falling
exist but are never kept. So the ensemble is a set of barely acceptable models, not a sample of all acceptable ones.
Two quick changes, 5 repeats each, did not remove the bias:

| R3 change | Coverage 80% | Per repeat | Truth inside the spread |
| --- | --- | --- | --- |
| none (`r3.scn`) | 0.64 | 0.50 0.80 0.85 0.75 0.30 | 0.38 |
| `fitness.complexity_weight` 0 | 0.72 | 0.95 0.70 0.90 0.75 0.30 | 0.51 |
| `fitness.threshold` 1.0 | 0.60 | 0.65 0.80 0.55 0.55 0.45 | 0.49 |

Removing the complexity penalty brings the pooled figure just inside the range, but repeat 4 is still 0.30 and the
PIT is still skewed, so `r3.scn` is unchanged and R3 stays open. The 2-repeat 0.875 from 2026-12-16 came from the
MinGW build. Runs are reproducible on one platform but not across compilers, because the math libraries differ in
the last bits. With MSVC the same two repeats give 0.65.

**R3 is calibrated: 20 repeats (2026-12-19).** The 5-repeat figure above was too few repeats to tell. Coverage per
repeat ranges from 0.3 to 1.0, so 5 repeats pooled have a standard error of about 0.09. `r3.scn` now has
`replicates = 20` and `timeout_s = 1800`, with its settings otherwise unchanged:

| Seeds (noise / rng) | Repeats | Coverage 80% | Standard error | Truth inside the spread | Failed forecasts | Wall time |
| --- | --- | --- | --- | --- | --- | --- |
| 7 / 1 (`r3.scn`; i7-9700, MSVC 2022 Release) | 20 | **0.79** (expected 0.7-0.9: met) | 0.044 | 0.68 | 13 / 400 | 7.3 min |
| 200 / 200 (other machine) | 20 | 0.77 | 0.044 | | | |
| 100 / 100 (other machine) | 5 | 0.77 | | | | |

On seeds 7 / 1 the first 5 repeats give exactly the earlier 0.50, 0.80, 0.85, 0.75 and 0.30; the other 15 range
from 0.4 to 1.0. The PIT histogram still leans low (78, 85, 66, 42, 31, 33, 31, 14, 13, 7), so the members
over-predict slightly. The members' structures show why: most fit Cyt with logistic growth (A_LOGIST), which levels
off, and Drug with a reversible exchange with a hidden species and no clearance, which levels off too; few make Cyt
depend on Drug, as the true model does. On 21 noisy points these mechanisms fit as well as the truth, so the data
can't tell them apart; it is not a bug.

**`run.extra_generations` (in 1.0.0, off by default) is experimental.** It keeps a run going for that many
generations after its best model first falls below the threshold, then picks the member. On R3 it did not help
(5 repeats each, other machine): 100 generations gave 0.71 and 300 gave 0.68. With `fitness.complexity_weight` 2
as well it gave 0.84 on seeds 7 / 1 but 0.73 on 100 / 100, and over 20 repeats on 200 / 200 0.81 (standard error
0.032) against 0.77, at three times the time per member. It stays, since 1.0.0 has it, but the defaults don't use it.

Still to do: run R1, R4 and R5 with 20 repeats as well, and give R2, R4 and R5 expected ranges.

## Integration release (M10)

- **Version.** 1.2.0 (1.0.0 was the first release, 2026-12-19; 1.1.0 adds `ens_get_member_parameters`; 1.2.0 adds
  the configuration key `fitness.horizon`), set once in
  `include/ensgen.h` (`ENSGEN_VERSION_MAJOR/MINOR/PATCH/STRING`); CMake reads it
  from there, and `ens_version()` returns it (unit test and C ABI check compare the two). The shared library's
  soname is `libensgen.so.1` (`libensgen.1.dylib`). Within major version 1 the ABI only grows.
- **Install.** `cmake --install` puts the header, the shared library, a CMake package (`find_package(ensgen)`,
  target `ensgen::ensgen`, compatible within the major version) and the API reference, README and example in
  `share/doc/ensgen`. SUNDIALS is linked into the library and not installed; the static library isn't installed.
- **API reference.** [docs/api.md](docs/api.md): every function and type, status codes, states, and the
  configuration keys with their actual defaults and ranges. Two tests keep it in step: `api_docs` (CTest) fails if
  a function or type of the header has no section or a section names something not in the header, and a unit test
  fails if the key table differs from the library's keys.
- **Example host.** [examples/host.c](examples/host.c), in C: configure, push data in two parts (the second
  re-scores the members), poll the status while waiting, read fitness, export a member, and forecast past the data.
  It runs as the test `example_host` in every build (0.1 s here) and, in CI, against the installed library on
  Linux, macOS and Windows, with the C ABI check (`examples/CMakeLists.txt` builds both from `find_package`).
- **Release.** `.github/workflows/release.yml`: pushing tag `v1.0.0` builds and tests on the three platforms, tests
  the installed library, and attaches `ensgen-1.0.0-<platform>` packages to a GitHub release. It fails if the tag
  doesn't match the header's version.
- **Fixed on the way:** `api.cpp` declared C++ helpers inside its `extern "C"` block. Clang
  (`-Wreturn-type-c-linkage`) and MSVC (C4190) reject this with warnings as errors, and GCC doesn't warn, so CI
  failed on every job except Linux GCC from M7 on, including the sanitizer jobs, which never reached their tests.
  Since the fix (`m9`, 2026-12-17) ThreadSanitizer and AddressSanitizer pass.

- **WebAssembly without pthreads:** `ens_wait` runs the work on the caller's thread until the ensemble is complete
  or stopped, ignoring its timeout (documented in the API reference). The two tests that need a second thread (stop
  while running; push from another thread) are now skipped there, as the per-thread error tests already were. Before
  this, the stop test waited on an ensemble that can't converge and the Emscripten job hung under Node.js. Honoring
  the timeout without threads would mean pausing a run inside its generation loop and resuming it on the next
  `ens_wait`; not done. The harness is now linked with `-sNODERAWFS=1` like the unit tests, so `harness_smoke`
  can read its scenario under Node.js.
- **CI:** passes on all seven jobs (Linux GCC and Clang, ThreadSanitizer, AddressSanitizer, Windows MSVC, macOS
  Clang, Emscripten under Node.js); the four native build jobs also test the installed library (`m10`, 2026-12-17).

Released: `v1.0.0` (`72d9c7e`, 2026-12-19), with the packages for Linux, macOS and Windows; `main` holds m6 to m10.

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

The build makes a shared library, a static library (used by the unit tests), the tests and the example host.
`-DENSGEN_WERROR=ON` treats warnings as errors, as CI does; `-DENSGEN_BUILD_TESTS=OFF` builds the libraries only. The
library needs the platform's thread library (`Threads::Threads`, linked automatically).

Install, then build the example host and the C ABI check against the installed library, as CI does:

```
cmake --install build --config Debug --prefix <prefix>
cmake -S examples -B build-examples -DCMAKE_PREFIX_PATH=<prefix>
cmake --build build-examples --config Debug
ctest --test-dir build-examples -C Debug --output-on-failure
```

A host project uses `find_package(ensgen 1)` and links `ensgen::ensgen`; see [docs/api.md](docs/api.md).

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
init.observed_from_data = true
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
