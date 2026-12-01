"""Cross-check for M3 (spec section 14): EnsGen trajectories match libRoadRunner, and exported models reproduce
EnsGen's trajectories in Tellurium.

For each model file, ensgen_sim (a test tool built with the tests) writes EnsGen's canonical export and simulates
the model. The export is loaded in Tellurium and simulated at the same times with tight tolerances; every species
must agree within 1e-5 relative: |EnsGen - libRoadRunner| <= 1e-5 |libRoadRunner| + 1e-10. The absolute term
covers values that decay to near zero, where both integrators are only accurate to their absolute tolerance.

Usage: python check_models_roadrunner.py ENSGEN_SIM MODEL.ant [MODEL.ant ...]
Exit code 0 if every model matches. Needs: pip install tellurium
"""
import csv
import io
import os
import subprocess
import sys

import numpy as np
import tellurium as te

T_END = 50.0
N = 100
REL = 1e-5
ABS = 1e-10


def run(tool, *args):
    return subprocess.run([os.path.abspath(tool), *args], check=True, capture_output=True, text=True).stdout


def main(tool, paths):
    failures = 0
    for path in paths:
        export = run(tool, "export", path)
        rows = list(csv.reader(io.StringIO(run(tool, "simulate", path, str(T_END), str(N), "1e-12", "1e-14"))))
        names = rows[0][1:]
        ens = np.array([[float(x) for x in r] for r in rows[1:]])

        r = te.loada(export)
        r.integrator.relative_tolerance = 1e-12
        r.integrator.absolute_tolerance = 1e-14
        r.integrator.maximum_num_steps = 1000000
        res = r.simulate(0, T_END, N + 1, ["time"] + [f"[{n}]" for n in names])
        rr = np.array(res)

        worst = 0.0
        worst_where = ""
        for j, n in enumerate(names, start=1):
            a, b = ens[:, j], rr[:, j]
            err = np.abs(a - b) / (np.abs(b) + ABS / REL)  # <= REL exactly when |a - b| <= REL |b| + ABS
            k = int(np.argmax(err))
            if err[k] > worst:
                worst, worst_where = err[k], f"{n} at t = {rr[k, 0]:g}: EnsGen {a[k]:.10g}, libRoadRunner {b[k]:.10g}"
        ok = worst <= REL
        failures += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {path}: {len(names)} species, max relative difference {worst:.2e}"
              + ("" if ok else f" ({worst_where})"))
    print(f"{len(paths) - failures} of {len(paths)} models match libRoadRunner (Tellurium {te.__version__})")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1], sys.argv[2:]))
