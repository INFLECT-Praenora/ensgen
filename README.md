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
| M1 | Expression compiler and model data structure | not started |
| M2 | Process-library parser | not started |
| M3 | ODE engine (CVODE), Antimony export | not started |
| M4 | Data store and fitness | not started |
| M5 | Mutation operators and a single run | not started |
| M6 | Speciation, full run, optional Levenberg–Marquardt | not started |
| M7 | Ensemble manager and threading | not started |
| M8 | Streaming data and the two-threshold lifecycle | not started |
| M9 | Test harness, reference problems, forecast evaluation | not started |
| M10 | Integration release and WebAssembly build | not started |

API functions of later milestones exist already and return `ENS_ERR_STATE` with a message naming the milestone.

## Build and test

Needs CMake 3.20 or later and a C++17 compiler (GCC, Clang or MSVC 2022). The test framework (doctest) is downloaded
at configure time.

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
