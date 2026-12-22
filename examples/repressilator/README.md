# Repressilator (BIOMD0000000012): first tests, 2026-12-21

Can ensgen fit an oscillator? We tried the repressilator (Elowitz and Leibler 2000, BioModels
BIOMD0000000012): three genes, each repressing the next in a ring, with a period of about 125 minutes.

**Data:** all six species (mRNAs `X`, `Y`, `Z` and proteins `PX`, `PY`, `PZ`), 0 to 300 minutes, 31 points,
1% noise. ensgen settings: `fitness.rel_sigma` 0.03, `fitness.threshold` 1, 20 models, rtol 1e-6, atol 1e-10.

## What works

Start ensgen from the published model (`init.mode` `seed`), with every parameter randomly set between half and
twice its published value. ensgen then gives 20 models in about 70 seconds, all oscillating:

![20 ensgen models of the repressilator](repressilator_start_within_2x.png)

Red dots: the data. Blue: the 20 models. Dashed black: the published model. The vertical line at 300 minutes is
the end of the data; to its right are the forecasts. One of the 20 models drifts away after about 450 minutes.

**With `fitness.horizon` 300 (2026-12-22).** The same run, but each model must also simulate to 600 minutes, the end
of the forecast (as in the Praenora demo). 20 models in 134 seconds, and none drifts away: all 20 still oscillate
with the published model to 600 minutes.

![20 ensgen models of the repressilator, with the horizon check](repressilator_start_within_2x_horizon.png)

## What didn't work

No model fit the data within the time shown:

| Starting point | Time tried |
|---|---|
| From scratch, with the demo's process library (all six species, or only the three proteins) | 9 min |
| From scratch, with the repressilator's 12 reactions added to that library (same two cases) | 6 min |
| From scratch, with only the repressilator's 12 reactions | 5 min |
| Published structure, every parameter starting at 1 | 5 min |
| Published structure, every parameter randomly between a tenth and 10 times its published value | 5 min |

So ensgen can't find the repressilator on its own yet. It needs both the right structure and parameters that
start close to the right values.

The library of the repressilator's own reactions was built with plbuild. It uses `ln(2)`, which ensgen reads
since `5472c26` (after v1.2.0).
