"""Structural check: can the lactate kinetics produce net lactate, and how much?

A property of the rate equations, not of one run: if q_W could never be
positive, W could not rise under any condition. The check is done twice, by
hand and numerically, and then compared with an actual perfusion run.

Usage:  python check_lactate.py      (about 4 s)
"""
import numpy as np

from cho.kinetics import kinetic_rates
from cho.parameters import PAR
from cho.solver import simulate


def qW_limits(par):
    """Largest possible lactate production and uptake [g / 10^9 cells / day].

    kinetics.py writes the net lactate flux as

        q_W = (Y_W_S / Y_X_S) * mu_XS^2 / mu_max_S  -  mu_XW / Y_X_W
              \\___ production, driven by glucose ___/   \\_ uptake _/

    mu_XS <= mu_max_S and mu_XW <= mu_max_W, so

        production <= Y_W_S * mu_max_S / Y_X_S     (plenty of glucose, little lactate)
        uptake     <= mu_max_W / Y_X_W             (no glucose, much lactate)

    The two bounds are never reached together: production needs glucose and
    uptake needs its absence. Net lactate therefore accumulates while glucose
    lasts, and can only be consumed once the glucose is gone.
    """
    production = par["Y_W_S"] * par["mu_max_S"] / par["Y_X_S"]
    uptake = par["mu_max_W"] / par["Y_X_W"]
    return production, uptake


def qW_scan(par, S_max=30.0, W_max=30.0, n=400):
    """Smallest and largest q_W on a grid of S, W in [0, S_max] x [0, W_max].

    A numerical check of qW_limits(): the extremes of the grid should sit
    just inside the analytic bounds.
    """
    S, W = np.meshgrid(np.linspace(0.0, S_max, n), np.linspace(0.0, W_max, n))
    q_W = kinetic_rates(0.0, S, W, par)[4]
    return float(q_W.min()), float(q_W.max())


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
