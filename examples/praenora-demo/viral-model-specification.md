# The viral demo model: specification

Source: [`viral.ant`](viral.ant). How the demo uses the model, and its results: [README](README.md).

Virus `x` infects target cells `y`, which become infected cells `I`. Infected cells produce virus. When the target cells run out, the virus declines.

```text
dx/dt = p*I - c*x
dy/dt = -beta*x*y
dI/dt = beta*x*y - delta*I
```

`x` and `y` are observed. `I` is hidden: ensgen does not see it.

## Parameters

| Symbol | Value | Unit | Meaning |
|---|---|---|---|
| `beta` | 0.04 | 1/(V·s) | Infection rate: how fast virus infects target cells |
| `p` | 1 | V/(C·s) | Virus production rate per infected cell |
| `c` | 0.5 | 1/s | Virus clearance rate (half-life about 1.4 s) |
| `delta` | 0.12 | 1/s | Infected-cell death rate (half-life about 5.8 s) |
| `x(0)` | 0.2 | V | Initial virus |
| `y(0)` | 10 | C | Initial target cells |
| `I(0)` | 0 | C | Initial infected cells |

**Units.** V is an arbitrary unit of virus and C an arbitrary unit of cells. The model file declares only the time unit, the second. The other units above follow from the equations and are not declared in the file. The second is the prototype's time unit; a real infection takes days.

**Where the values come from.** They were chosen by hand, not measured or fitted to patient data. They put the virus peak near t = 20 s, the end of the observation window, and keep `x` and `y` between 0 and 10. In the demo, `beta` is drawn for each patient from uniform(0.035, 0.045), which replaces the 0.04 in the file.

## What happens when a value changes

With the values above, the virus peaks at 8.8 V at t = 19.4 s. Each row changes one value and keeps the others:

| Changed | Halved: virus peak | Doubled: virus peak |
|---|---|---|
| `beta` | 5.4 V at 35 s | 11 V at 12 s |
| `p` | 2.7 V at 31 s | 22 V at 13 s |
| `c` | 17.7 V at 17 s | 3.0 V at 29 s |
| `delta` | 12.6 V at 20 s, then a slower decline | 4.5 V at 21 s, then a faster decline |
| `x(0)` | 8.8 V at 21 s | 8.9 V at 17 s |
| `y(0)` | 2.7 V at 31 s | 22 V at 13 s |

These are simulations of the model alone. ensgen was not rerun with the changed values.

Whether the infection spreads depends on the basic reproduction number, which has no unit:

```text
R0 = beta * p * y(0) / (c * delta) = 6.7
```

If R0 is below 1, the virus dies out without a peak.
