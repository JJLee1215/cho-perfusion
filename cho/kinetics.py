"""
Specific rates per cell: growth, death, consumption, production.
"""
import numpy as np


def kinetic_rates(X, S, W, par):
    """Return mu_g, mu_d, mu_X, q_S, q_W, q_P at the current state.

    S and W may be scalars or arrays of the same shape (one entry per run),
    which lets many scenarios share one call (see scenario_solver.py, stochastic.py).

    One run, net growth rate mu_X [1/day]:

    >>> from cho.parameters import PAR
    >>> round(float(kinetic_rates(10.0, 4.0, 0.2, PAR)[2]), 5)
    0.58197

    The same run and a second one (S = 8, W = 1) in a single call; X is not
    used by the rates, so it may stay a scalar:

    >>> S, W = np.array([4.0, 8.0]), np.array([0.2, 1.0])
    >>> np.round(kinetic_rates(10.0, S, W, PAR)[2], 5)
    array([0.58197, 0.53605])
    """
    S = np.maximum(S, 0.0)  # keep negative values out of the kinetics
    W = np.maximum(W, 0.0)

    # Growth on glucose (inhibited by lactate) and on lactate (inhibited by glucose)
    mu_XS = par["mu_max_S"] * S / (par["K_S"] + S) * par["K_I_W"] / (par["K_I_W"] + W)
    mu_XW = par["mu_max_W"] * W / (par["K_W"] + W) * par["K_I_S"] / (par["K_I_S"] + S)

    # Death from lactate toxicity and glucose starvation
    mu_dW = par["mu_d_max_W"] * W / (par["K_d_W"] + W)
    mu_dS = par["mu_d_max_S"] * par["K_d_S"] / (par["K_d_S"] + S)

    mu_g = mu_XS + mu_XW   # gross growth
    mu_d = mu_dW + mu_dS   # death
    mu_X = mu_g - mu_d     # net growth

    # Glucose: growth + maintenance (maintenance stops as S -> 0)
    q_S = mu_XS / par["Y_X_S"] + par["m_S"] * S / (par["K_S"] + S)

    # Lactate: production - uptake (negative = consumed)
    #q_WS = par["Y_W_S"] * (mu_XW / par["mu_max_S"]) * (mu_XS / par["Y_X_S"])
    q_WS = par["Y_W_S"] * (mu_XS / par["mu_max_S"]) * (mu_XS / par["Y_X_S"])
    q_WX = mu_XW / par["Y_X_W"]
    q_W = q_WS - q_WX

    # mAb: Luedeking-Piret
    q_P = par["Y_P_XA"] * mu_g + par["Y_P_XB"]

    return mu_g, mu_d, mu_X, q_S, q_W, q_P