"""Purpose: find which inputs the KPIs actually respond to, by moving each
one 10 % up and down on its own.

Output: cho_results/fig_tornado.png                 top 8 kinetic parameters
        cho_results/fig_ic_sensitivity.png          initial conditions
        cho_results/fig_sensitivity_map.png         16 parameters x 7 KPIs
        cho_results/fig_operating_sensitivity.png   operating conditions

Notes:  about 1 min. Everything is measured on the recycle case. KPIs are
        taken over WINDOW, the whole run by default; set WINDOW = (16, 20)
        below for the late window the earlier runs used.
"""
from cho.metrics import KPI_NAMES, WINDOW, window_label
from cho.plots import (OP_LABELS, plot_ic_sensitivity, plot_sensitivity_map,
                       plot_tornado)
from cho.sensitivity import (initial_condition_sensitivity,
                             operating_sensitivity, parameter_sensitivity)

MODE = "recycle"

# 1. Kinetic parameters +/- 10%
base, sens = parameter_sensitivity(MODE, window=WINDOW)
print(f"\n=== Base case (recycle, {window_label(WINDOW)}) ===")
for n in KPI_NAMES:
    print(f"  {n:>14}: {base[n]:.5g}")

print("\n=== Parameter sensitivity of productivity (ranked) ===")
print(f"{'parameter':>12} {'+10%':>9} {'-10%':>9} {'S':>8}")
for k in sorted(sens, key=lambda k: abs(sens[k]['S']['productivity']), reverse=True):
    s = sens[k]
    print(f"{k:>12} {s['plus']['productivity']:+8.3f}% {s['minus']['productivity']:+8.3f}% "
          f"{s['S']['productivity']:+8.4f}")

# 2. Initial conditions
_, ic = initial_condition_sensitivity(MODE, window=WINDOW)
print("\n=== Initial-condition sensitivity of productivity ===")
for name, c in ic.items():
    minus = f"{c['minus']['productivity']:+.4f}%" if "minus" in c else "n/a"
    print(f"  {name}:  +: {c['plus']['productivity']:+.4f}%   -: {minus}")

# 3. Figures
paths = [plot_tornado(sens, "fig_tornado.png",
                      "Top 8 kinetic parameters (perfusion with recycle)",
                      top=8, window=WINDOW),
         plot_ic_sensitivity(ic, "fig_ic_sensitivity.png", window=WINDOW),
         plot_sensitivity_map(sens, KPI_NAMES, "fig_sensitivity_map.png")]
print("\nSaved: " + ", ".join(str(p) for p in paths))

# 4. Operating conditions +/- 10%
_, op_sens = operating_sensitivity(MODE, window=WINDOW)
print(f"\n=== Operating-condition sensitivity ({window_label(WINDOW)}) ===")
print(f"{'condition':>17} {'prod +10%':>10} {'prod -10%':>10} {'eff +10%':>9} {'eff -10%':>9}")
for k, s in op_sens.items():
    print(f"{k:>17} {s['plus']['productivity']:+9.2f}% {s['minus']['productivity']:+9.2f}% "
          f"{s['plus']['efficiency']:+8.2f}% {s['minus']['efficiency']:+8.2f}%")
path = plot_tornado(op_sens, "fig_operating_sensitivity.png",
                    "Operating-condition sensitivity (perfusion with recycle)",
                    labels=OP_LABELS, figsize=(8, 3.5), window=WINDOW)
print(f"Saved: {path}")