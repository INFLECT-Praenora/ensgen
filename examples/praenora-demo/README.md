# Praenora January demo: the viral model

A demo model for [praenora-prototype-2701](https://github.com/INFLECT-Praenora/praenora-prototype-2701)
(private) whose data are still changing when the observation window ends, so the 100 ensgen
candidates forecast differently. The prototype's demo has used it since 2026-12-20 (commit `6ad3290`).
Its earlier model, `toy.xml`, decays to zero before t = 20 and gives flat forecasts; it stays there, in
`workflow.yaml`, as a backup.

## The model

A within-host infection. Virus `x` infects target cells `y`, which become infected cells `I` (not
observed); infected cells make virus, and virus and infected cells are cleared. The source is
[`viral.ant`](viral.ant) (Antimony):

```text
J1: y => I; beta*y*x;     // beta  = 0.04 (drawn per patient)
J2:   => x; p*I;          // p     = 1
J3: x => ; c*x;           // c     = 0.5
J4: I => ; delta*I;       // delta = 0.12
x = 0.2; y = 10; I = 0;   // time in seconds
```

[`viral.xml`](viral.xml) is the SBML that test-patient-data-gen reads, generated from it. After
editing `viral.ant`, regenerate it with:

```sh
python -c "import antimony; antimony.loadAntimonyFile('viral.ant'); open('viral.xml', 'w').write(antimony.getSBMLString('viral'))"
```

At t = 20 the viral load is near its peak and the target cells are still falling. Every process is in
ensgen's process library (`A_CONV` with `M_LIN`, `A_SYN` with `M_LIN`, `A_DEG`).

**Source.** The structure is the standard target-cell-limited model of viral dynamics (Perelson, *Nat. Rev.
Immunol.* 2:28-36, 2002; Baccam et al., *J. Virol.* 80:7590-7599, 2006), in its simplest form, without an eclipse
phase or target-cell renewal. The parameter values and initial values are not from those papers or from data: we
chose them so that the viral load peaks near the end of the observation window (t = 20), and the time unit, seconds,
is the prototype's, not a biological one.

## How the prototype uses it

Nothing has to be copied by hand. The prototype pins `external/ensgen` to
[`v1.2.0`](https://github.com/INFLECT-Praenora/ensgen/releases/tag/v1.2.0), and its build stages
`viral.xml` from this directory. To run the demo, launch `workflow-demo.yaml` as the prototype's
README describes. The settings that matter:

| Setting | Where | Why |
|---|---|---|
| `"base_model": "viral"`, `beta` drawn from uniform(0.035, 0.045) | `workflow/data/request-demo.json` | the model, with one parameter that varies by patient |
| `rel_sigma: 0.03` | `propose` step | the data's noise is 1% of each variable's scale; at the module's default (0.1) many candidates miss the data visibly, and a few forecasts run up to about 100, which flattens the shared y axis |
| `horizon: 10.0` | `propose` and `predict` steps | ensgen's `fitness.horizon`: a member must also simulate to the forecast's end, t = 30 |
| `rtol: 1.0e-6`, `atol: 1.0e-10` | `propose` step | sim-core's own tolerances, so that ensgen checks a member as strictly as the simulator that forecasts with it |

## Result

`workflow-demo.yaml` at the prototype's commit `6ad3290`, with ensgen v1.2.0, in its Docker image
(linux/amd64) on a Windows x86-64 host, 2026-12-20: all 100 members converge and all 100 have
trajectories to t = 30. The run takes about 100 s: 89 s in `propose`, 10 s in `predict`. "Converge" is
ensgen's check (fitness below 1, and it simulates to t = 30); "have trajectories" is sim-core's
(`simcore-predict` marks the candidate `used`: it ran, its values are finite, and it is admissible).

Seeds 2, 3 and 4 also gave 100 of 100 on that machine. The result depends on the platform: the same seed
evolves different members on another one. The prototype's finding 27 reports 100 of 100 on macOS arm64, and
99 in the Docker image emulated there, where one member failed in sim-core's solver (`CV_CONV_FAILURE`).

Without `horizon` and the tolerances (ensgen v1.0.0, 2026-12-19), 94 of 100 had trajectories in about
60 s; the other 6 converged in ensgen but failed in sim-core.

All 100 candidates overlaid; the dashed line is t = 20, the window's end:

![The 100 candidates overlaid](ensemble_overlay.png)

One row per candidate, with the data:

![A row per candidate](ensemble_grid.png)

## Models tried

Before the demo model was chosen (ensgen v1.0.0, without `fitness.horizon`), each through ensgen's harness
(`tests/harness`) with the prototype's settings (population 30, 300 generations, threshold 1), 100 members, data
t = 0 to 20 and forecasts to 30:

| Model | Still changing at t = 20 | Time for 100 | Outcome |
|---|---|---|---|
| Viral (this one) | yes | 7 s | chosen |
| Viral, faster (peak at t = 15) | yes | 18 to 27 s | members miss the decline after the peak; flat forecasts |
| Predator-prey (Lotka-Volterra) | yes, oscillates | 10 of 100 in 30 min | too slow for the 300 s timeout |
| Absorption-elimination | barely | 1 s | flat forecasts |
| Toy decay (the prototype's) | no | | flat forecasts |
