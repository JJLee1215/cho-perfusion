"""Regression check: the vectorized scenarios must agree with solver.simulate().

scenarios.py writes the perfusion/recycle balances a second time, per unit
volume, so that hundreds of recycle ratios can be integrated at once. This
script runs the same cases both ways and compares them, so the two routes
cannot drift apart unnoticed.

Harvested mAb, fresh medium, productivity and efficiency come from the same
RK4 states and must match to round-off. The time averages are integrated by
RK4 in scenarios.py but by the trapezoid rule in metrics.py, so they agree
only to the trapezoid error (~1e-7 relative at h = 0.002).

Usage:  python check_scenarios.py      (about 10 s)
"""
import numpy as np

from cho.metrics import KPI_NAMES, window_kpis
from cho.parameters import OP, PAR
from cho.scenarios import simulate_scenarios
from cho.solver import simulate

CASES = [("perfusion", 0.0), ("recycle", 0.5)]
WINDOWS = [(0.0, 20.0), (16.0, 20.0)]
EXACT = 1e-12      # same RK4 states: round-off only
AVERAGE = 1e-5     # RK4 integral vs trapezoid rule

failures = 0
for window in WINDOWS:
    print(f"\n=== KPI window day {window[0]:g}-{window[1]:g} ===")
    _, kpi, _ = simulate_scenarios(r=[r for _, r in CASES], window=window)
    for i, (mode, r) in enumerate(CASES):
        t, y = simulate(mode)
        ref = window_kpis(t, y, OP, PAR, *window)
        for name, col in (("M_harvest", 5), ("M_fresh", 6)):   # window edges are grid points
            ref[name] = np.interp(window[1], t, y[:, col]) - np.interp(window[0], t, y[:, col])

        print(f"\n{mode} (r = {r})")
        print(f"{'quantity':>14} {'scenarios':>15} {'simulate':>15} {'rel.diff':>10}  ok")
        for name in KPI_NAMES + ["M_harvest", "M_fresh"]:
            a, b = float(kpi[name][i]), float(ref[name])
            rel = abs(a - b) / max(abs(b), 1e-30)
            tol = AVERAGE if name.endswith("_avg") or name == "glucose_yield" else EXACT
            ok = rel <= tol
            failures += not ok
            print(f"{name:>14} {a:15.9f} {b:15.9f} {rel:10.1e}  {'ok' if ok else 'FAIL'}")

print("\nAll checks passed." if not failures else f"\n{failures} check(s) FAILED.")
raise SystemExit(1 if failures else 0)
