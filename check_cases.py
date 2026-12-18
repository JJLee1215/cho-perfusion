"""Purpose: find how much the two recycle recovery efficiencies matter,
eta_S (glucose recovered) and eta_W (lactate removed).

Output: cho_results/fig_cases.png      four named cases vs conventional perfusion
        cho_results/fig_recovery.png   each efficiency swept from 0 to 100 %

Notes:  about 20 s. The two halves ask the same question from two directions.
        The cases pick two operating points and are measured against
        conventional perfusion; the sweeps cover the whole range and are
        measured against the recycle base case. KPIs are taken over WINDOW,
        the whole run by default.
"""
from cho.metrics import WINDOW, window_label
from cho.plots import plot_case_comparison, plot_efficiency_sweep
from cho.sensitivity import compare_to_conventional, efficiency_sweep

CASES = {
    "Case 1\nbase":          {},
    "Case 2\nηS=80%":        {"eta_S": 0.8},
    "Case 3\nηW=90%":        {"eta_W": 0.9},
    "Case 4\nηS=80%, ηW=90%": {"eta_S": 0.8, "eta_W": 0.9},
}
ETA_S = [1.0, 0.75, 0.5, 0.25, 0.0]   # eta_W stays at its OP value
ETA_W = [0.0, 0.25, 0.5, 0.75, 1.0]   # eta_S stays at its OP value

# 1. Named cases vs conventional perfusion
conv, res = compare_to_conventional(CASES, window=WINDOW)
print(f"\n=== Improvement vs conventional perfusion ({window_label(WINDOW)}) ===")
print(f"{'case':>30} {'productivity':>13} {'efficiency':>11}")
print(f"{'Conventional':>30} {conv['productivity']:13.4f} {conv['efficiency']:11.4f}")
for name, (k, d) in res.items():
    print(f"{name:>30} {k['productivity']:7.4f} ({d['productivity']:+5.1f}%) "
          f"{k['efficiency']:.4f} ({d['efficiency']:+5.1f}%)")

path = plot_case_comparison(conv, {name: k for name, (k, _) in res.items()},
                            "fig_cases.png", window=WINDOW)
print(f"\nSaved: {path}")

# 2. Each efficiency swept over its whole range. Base case: recycle r = 0.5
sweeps = {}
for key, values in [("eta_S", ETA_S), ("eta_W", ETA_W)]:
    base, rows = efficiency_sweep(key, values, window=WINDOW)
    sweeps[key] = rows
    print(f"\n=== {key} sweep ({window_label(WINDOW)}) ===")
    print(f"{key:>6} {'productivity':>13} {'d prod.':>9} {'d eff.':>9}")
    for v, k, d in rows:
        print(f"{v:6.0%} {k['productivity']:13.6f} {d['productivity']:+8.3f}% "
              f"{d['efficiency']:+8.3f}%")

path = plot_efficiency_sweep(sweeps["eta_S"], sweeps["eta_W"], "fig_recovery.png")
print("\nNote: changes below ~0.03 % are within the RK4 error at h = 0.002 day "
      "(run_rk4_step_eval.py).")
print(f"Saved: {path}")
