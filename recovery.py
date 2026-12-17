"""Effect of glucose recovery (eta_S) and lactate removal (eta_W), one at a time.
Base case: recycle r = 0.5, eta_S = 100 %, eta_W = 0 %.

Usage:  python recovery.py      (about 5 s)
"""
from cho.metrics import WINDOW, window_label
from cho.plots import plot_efficiency_sweep
from cho.sensitivity import efficiency_sweep

ETA_S = [1.0, 0.75, 0.5, 0.25, 0.0]   # eta_W stays 0
ETA_W = [0.0, 0.25, 0.5, 0.75, 1.0]   # eta_S stays 1

for key, values in [("eta_S", ETA_S), ("eta_W", ETA_W)]:
    base, rows = efficiency_sweep(key, values, window=WINDOW)
    print(f"\n=== {key} sweep ({window_label(WINDOW)}) ===")
    print(f"{key:>6} {'productivity':>13} {'d prod.':>9} {'d eff.':>9}")
    for v, k, d in rows:
        print(f"{v:6.0%} {k['productivity']:13.6f} {d['productivity']:+8.3f}% {d['efficiency']:+8.3f}%")
    if key == "eta_S":
        rows_S = rows
    else:
        rows_W = rows

plot_efficiency_sweep(rows_S, rows_W, "fig_recovery.png")
print("\nNote: changes below ~0.03 % are within the RK4 error at h = 0.002 day (convergence.py).")
print("Saved: fig_recovery.png")