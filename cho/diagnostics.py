"""Structural checks of the kinetic model."""
import numpy as np

from .kinetics import kinetic_rates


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
