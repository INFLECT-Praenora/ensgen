# R3: how we add noise and check the forecasts

A worked example of the forecast check in the test harness, on one set of 31 time points. The harness settings are
in [`tests/scenarios/r3.scn`](../../tests/scenarios/r3.scn) and the results in the
[main README](../../README.md#test-harness-m9).

In short: we simulate a known model, add noise, give ensgen the first 21 time points, and check how often the last
10 fall inside its 80% forecast range. The spec asks for 70-90%. R3 gets 79%.

## The model

R3 has two compartments, blood and tissue, and one hidden species
([`r3_two_compartments.ant`](../../tests/data/models/r3_two_compartments.ant)).

| Species | Does ensgen get data for it? |
|---|---|
| Drug in blood (Drug) | Yes |
| Drug in tissue | **No: this is the hidden species** |
| Cytokine in tissue (Cyt) | Yes |

The drug moves between blood and tissue and is cleared from blood. In tissue it switches on production of the
cytokine, which also decays.

## Adding the noise

1. Simulate the model to get the exact values at t = 0, 1, ..., 30.
2. For each species, set **σ = 5% of its largest exact value**. Every time point of that species uses the same σ.
   - Cyt: the largest value is 3.29 (at t = 8), so σ = 0.165.
   - Drug: the largest value is 20 (at t = 0), so σ = 1.
3. For every value, draw a separate random number z from the standard normal distribution. Then
   **data = exact value + σ × z**.

For example, Cyt at t = 7 has the exact value 3.28 and z = +1.34. The noise is 0.165 × 1.34 = +0.22, so the data
value is 3.50.

Because σ depends on the largest value and not the current one, the noise is relatively large where a species is
low, and a data value can even be negative.

The tables show rounded values, so some sums are off by 0.01.

**Given to ensgen (21 points, the data columns only):**

| t | Cyt exact | z | noise | **Cyt data** | Drug exact | z | noise | **Drug data** |
|---|---|---|---|---|---|---|---|---|
| 0 | 1.00 | 0.00 | 0.00 | 1.00 | 20.00 | −1.74 | −1.74 | 18.26 |
| 1 | 1.25 | +0.30 | +0.05 | 1.30 | 15.59 | −1.34 | −1.34 | 14.25 |
| 2 | 1.92 | −0.27 | −0.05 | 1.88 | 13.82 | −1.36 | −1.36 | 12.46 |
| 3 | 2.47 | −0.89 | −0.15 | 2.32 | 12.93 | −0.35 | −0.35 | 12.58 |
| 4 | 2.84 | −0.45 | −0.07 | 2.76 | 12.35 | −2.31 | −2.31 | 10.03 |
| 5 | 3.07 | −0.99 | −0.16 | 2.91 | 11.87 | −0.19 | −0.19 | 11.68 |
| 6 | 3.21 | +0.06 | +0.01 | 3.22 | 11.43 | −0.96 | −0.96 | 10.48 |
| 7 | 3.28 | +1.34 | +0.22 | 3.50 | 11.03 | +0.89 | +0.89 | 11.92 |
| 8 | 3.29 | −0.49 | −0.08 | 3.21 | 10.64 | +0.96 | +0.96 | 11.59 |
| 9 | 3.28 | −0.62 | −0.10 | 3.18 | 10.26 | +1.39 | +1.39 | 11.65 |
| 10 | 3.25 | +0.49 | +0.08 | 3.33 | 9.90 | +0.77 | +0.77 | 10.67 |
| 11 | 3.19 | +0.36 | +0.06 | 3.25 | 9.55 | −0.05 | −0.05 | 9.50 |
| 12 | 3.13 | +0.11 | +0.02 | 3.15 | 9.21 | +0.86 | +0.86 | 10.07 |
| 13 | 3.06 | −0.93 | −0.15 | 2.91 | 8.89 | +1.51 | +1.51 | 10.39 |
| 14 | 2.98 | −0.03 | 0.00 | 2.98 | 8.57 | −0.65 | −0.65 | 7.92 |
| 15 | 2.90 | +0.70 | +0.11 | 3.02 | 8.27 | +0.61 | +0.61 | 8.88 |
| 16 | 2.82 | −1.34 | −0.22 | 2.60 | 7.98 | −0.04 | −0.04 | 7.94 |
| 17 | 2.73 | −0.46 | −0.08 | 2.66 | 7.70 | +1.44 | +1.44 | 9.14 |
| 18 | 2.65 | −1.90 | −0.31 | 2.33 | 7.43 | −0.84 | −0.84 | 6.59 |
| 19 | 2.56 | −1.29 | −0.21 | 2.35 | 7.17 | −0.30 | −0.30 | 6.86 |
| 20 | 2.47 | −1.84 | −0.30 | 2.17 | 6.91 | +0.36 | +0.36 | 7.27 |

**Held back for the check (10 points):**

| t | Cyt exact | z | noise | **Cyt data** | Drug exact | z | noise | **Drug data** |
|---|---|---|---|---|---|---|---|---|
| 21 | 2.38 | −0.24 | −0.04 | 2.34 | 6.67 | +0.26 | +0.26 | 6.93 |
| 22 | 2.29 | −1.27 | −0.21 | 2.09 | 6.43 | −1.64 | −1.64 | 4.79 |
| 23 | 2.21 | +0.27 | +0.04 | 2.25 | 6.21 | +0.36 | +0.36 | 6.57 |
| 24 | 2.12 | +0.16 | +0.03 | 2.15 | 5.99 | −0.12 | −0.12 | 5.87 |
| 25 | 2.03 | −0.19 | −0.03 | 2.00 | 5.78 | −0.24 | −0.24 | 5.54 |
| 26 | 1.95 | −2.52 | −0.41 | 1.53 | 5.57 | −0.16 | −0.16 | 5.42 |
| 27 | 1.86 | −0.54 | −0.09 | 1.78 | 5.38 | +0.22 | +0.22 | 5.60 |
| 28 | 1.78 | −0.05 | −0.01 | 1.77 | 5.19 | −1.82 | −1.82 | 3.37 |
| 29 | 1.70 | +0.11 | +0.02 | 1.72 | 5.00 | +1.55 | +1.55 | 6.56 |
| 30 | 1.62 | −1.53 | −0.25 | 1.37 | 4.83 | −0.86 | −0.86 | 3.97 |

## Computing the 80% forecast range

ensgen fitted 20 models to the 21 points above. We compute a range for each species at each held-back time point.
This is Cyt at t = 26.

**1. Take the 20 models' predictions.** Sorted:

1.24, 1.61, 1.62, 1.65, 1.68, 1.70, 1.81, 2.14, 2.25, 2.25, 2.26, 2.26, 2.29, 2.33, 2.34, 2.38, 2.41, 2.45, 2.54,
2.70

**2. Allow for the measurement noise.** The models predict values without noise, but the held-back data have noise.
So we replace each prediction with a normal curve centered on it, with the same σ (0.165), and average the 20
curves into one distribution. This is like adding random noise to every prediction many times, but it is calculated
directly, without random draws.

**3. Drop the lowest 10% and the highest 10%.** The middle 80% is the forecast range:

| | 10th percentile | 90th percentile |
|---|---|---|
| The 20 predictions only | 1.62 | 2.45 |
| **With the noise (what we use)** | **1.51** | **2.57** |

**4. Check the held-back data.** The value at t = 26 is 1.53. It is between 1.51 and 2.57, so it counts as inside.

## The result

| t | Cyt range | Cyt data | Inside? | Drug range | Drug data | Inside? |
|---|---|---|---|---|---|---|
| 21 | 2.07 to 2.69 | 2.34 | yes | 5.75 to 8.88 | 6.93 | yes |
| 22 | 1.97 to 2.66 | 2.09 | yes | 5.51 to 8.77 | 4.79 | **no** |
| 23 | 1.85 to 2.63 | 2.25 | yes | 5.27 to 8.68 | 6.57 | yes |
| 24 | 1.74 to 2.61 | 2.15 | yes | 5.02 to 8.60 | 5.87 | yes |
| 25 | 1.62 to 2.59 | 2.00 | yes | 4.76 to 8.56 | 5.54 | yes |
| 26 | 1.51 to 2.57 | 1.53 | yes | 4.49 to 8.56 | 5.42 | yes |
| 27 | 1.41 to 2.56 | 1.78 | yes | 4.22 to 8.61 | 5.60 | yes |
| 28 | 1.31 to 2.55 | 1.77 | yes | 3.94 to 8.69 | 3.37 | **no** |
| 29 | 1.22 to 2.54 | 1.72 | yes | 3.67 to 8.75 | 6.56 | yes |
| 30 | 1.13 to 2.53 | 1.37 | yes | 3.40 to 8.74 | 3.97 | yes |

Cyt has 10 of 10 inside and Drug 8 of 10, so this example scores 18 of 20, or 90%.

One example says little, because the score varies a lot from one set of noise to the next (from 30% to 100%). The
real test repeats all of this 20 times with different noise. That gives 400 checks (20 repeats × 10 time points ×
2 species), and 315 of them are inside: **79%**, with a standard error of about 4 points.

## Noisy data or exact values?

The held-back points could also be checked against the exact values. The range then leaves out the noise too:

| Compared with | Forecast range | Cyt at t = 26 | R3 over 20 repeats |
|---|---|---|---|
| **Noisy data (what we use)** | Models and noise | 1.53 in 1.51 to 2.57: inside | **79%** |
| Exact values | Models only | 1.95 in 1.62 to 2.45: inside | 68% |

We use the noisy data because real patient data are noisy too. Herbert agreed to this on 2026-12-21.

## About these numbers

- The method is the harness's own ([`harness.cpp`](../../tests/harness/harness.cpp)), but this example was made
  separately, in Python with the ensgen library, on 2026-12-21. Its random numbers (NumPy `default_rng`, seed 7 for
  Cyt and 8 for Drug) are not the ones in the real test, so it is not one of the 20 repeats.
- ensgen used the settings in `r3.scn`, with `rng.seed` 1.
- In the real test, a model that can't be simulated to t = 30 is left out of the range (13 of 400 models). All 20
  worked here.
