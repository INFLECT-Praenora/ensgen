# Praenora January demo: the viral model

A demo model for [praenora-prototype-2701](https://github.com/INFLECT-Praenora/praenora-prototype-2701)
(private) whose data are still changing when the observation window ends, so the 100 ensgen
candidates forecast differently. It replaces the prototype's `toy.xml`, which decays to zero
before t = 20 and gives flat forecasts. `toy.xml` stays there as a backup.

## The model

[`viral.xml`](viral.xml) (SBML) is a within-host infection. Virus `x` infects target cells `y`,
which become infected cells `I` (not observed); infected cells make virus, and virus and infected
cells are cleared:

```text
y -> I     beta*y*x      beta  = 0.04 (drawn per patient)
  -> x     p*I           p     = 1
x ->       c*x           c     = 0.5
I ->       delta*I       delta = 0.12
x(0) = 0.2, y(0) = 10, I(0) = 0; time in seconds
```

At t = 20 the viral load is still rising and the target cells still falling. Every process is in
ensgen's process library (`A_CONV` with `M_LIN`, `A_SYN` with `M_LIN`, `A_DEG`).

**Source.** The structure is the standard target-cell-limited model of viral dynamics (Perelson, *Nat. Rev.
Immunol.* 2:28-36, 2002; Baccam et al., *J. Virol.* 80:7590-7599, 2006), in its simplest form, without an eclipse
phase or target-cell renewal. The parameter values and initial values are not from those papers or from data: we
chose them so that the viral load peaks near the end of the observation window (t = 20), and the time unit, seconds,
is the prototype's, not a biological one.

## Using it in the prototype

1. Put `viral.xml` in `workflow/models/`.
2. In `workflow/data/request.json`:

   ```json
   "base_model": "viral",
   "random_parameters": { "beta": "uniform(0.035, 0.045)" },
   ```

3. In `workflow/workflow-demo.yaml`, under the `propose` step's `parameters`, add
   `rel_sigma: 0.03`. The data's noise is 1% of each variable's scale; at the module's default
   (0.1) many candidates miss the data visibly, and a few forecasts run up to about 100, which
   flattens the shared y axis.
4. Optionally pin `external/ensgen` to [`v1.0.0`](https://github.com/INFLECT-Praenora/ensgen/releases/tag/v1.0.0)
   (the prototype's finding 12).

## Result

`workflow-demo.yaml` in the prototype's Docker image (linux/amd64, Windows x86-64 host,
2026-12-19), with ensgen v1.0.0: all 100 members converge, the run takes about 60 s (the invoke
timeout is 300 s), and 94 candidates have trajectories. The other 6 converge in ensgen but fail in
sim-core's CVODE past the window (`CV_CONV_FAILURE`).

All 100 candidates overlaid; the dashed line is t = 20, the window's end:

![The 100 candidates overlaid](ensemble_overlay.png)

One row per candidate, with the data:

![A row per candidate](ensemble_grid.png)

## Models tried

Each through ensgen's harness (`tests/harness`) with the prototype's settings (population 30,
300 generations, threshold 1), 100 members, data t = 0 to 20 and forecasts to 30:

| Model | Still changing at t = 20 | Time for 100 | Outcome |
|---|---|---|---|
| Viral (this one) | yes | 7 s | chosen |
| Viral, faster (peak at t = 15) | yes | 18 to 27 s | members miss the decline after the peak; flat forecasts |
| Predator-prey (Lotka-Volterra) | yes, oscillates | 10 of 100 in 30 min | too slow for the 300 s timeout |
| Absorption-elimination | barely | 1 s | flat forecasts |
| Toy decay (the prototype's) | no | | flat forecasts |
