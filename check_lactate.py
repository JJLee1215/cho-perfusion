"""Structural check: can the lactate kinetics produce net lactate, and how much?

Compares the analytic bounds on q_W with a scan over S and W, and with the
lactate actually reached by a perfusion run.

Usage:  python check_lactate.py      (about 4 s)
"""
from cho.diagnostics import qW_limits, qW_scan
from cho.parameters import PAR
from cho.solver import simulate

production, uptake = qW_limits(PAR)
q_min, q_max = qW_scan(PAR)

print("q_W = (Y_W_S/Y_X_S) * mu_XS^2 / mu_max_S  -  mu_XW / Y_X_W")
print("      \\___ production from glucose ____/     \\_ uptake _/\n")
print(f"{'':28} {'analytic bound':>15} {'scan over S, W':>15}")
print(f"{'largest production  (+q_W)':28} {production:15.4f} {q_max:15.4f}")
print(f"{'largest uptake      (-q_W)':28} {-uptake:15.4f} {q_min:15.4f}")

if q_max > 0:
    print(f"\n=> Net lactate production is possible: q_W reaches +{q_max:.4f},")
    print(f"   about {production / uptake:.0f}x the largest uptake rate, so W rises")
    print("   while glucose lasts and can only fall once glucose runs out.")
else:
    print("\n=> q_W <= 0 everywhere: W can only decrease.")

t, y = simulate("perfusion")
print(f"\nPerfusion run: W starts at {y[0, 2]:.2f} g/L, "
      f"peaks at {y[:, 2].max():.2f} g/L, ends at {y[-1, 2]:.2f} g/L.")
print("Compare with the reference model (Zhao), where W rises to ~2.7 g/L.")
