"""Monte Carlo (stochastic) version of the perfusion model.

Why only X is random
--------------------
dice -> X changes randomly -> S consumption and P, W production follow X
        (directly random)      (fluctuate only indirectly, through X)

Only cell events are random: division, death and removal by bleed. Glucose,
lactate and mAb are present as ~10^20 molecules, so their own randomness is
negligible; they are computed deterministically from the random X. Their
fluctuations are therefore inherited from X, and X is the variable compared
with RK4.

Method: tau-leaping on a scaled-down reactor. omega = number of cells per
1 unit of X (10^9 cells/L in the real reactor); e.g. omega = 25 -> ~1000 cells
at X_set = 40.

WARNING: the bleed rule and the S, W, P balances below are hand-kept copies
of flows.py and model.py. Nothing imports them and no check compares them,
so edit them here too.
"""
import numpy as np

from .kinetics import kinetic_rates
from .parameters import OP, PAR, Y0

# kinetic_rates() takes arrays, so all runs are evaluated in one call.


def monte_carlo(mode="perfusion", omega=25, n_runs=200, dt=0.002, T_final=20,
                op=OP, par=PAR, y0=Y0, seed=42):
    """Return t and Xs (time x runs): X trajectories of n_runs stochastic runs."""
    rng = np.random.default_rng(seed)
    n_steps = int(round(T_final / dt)) 
    t = np.arange(n_steps + 1) * dt

    n = np.full(n_runs, int(round(y0[0] * omega)))         # cell count per run
    S = np.full(n_runs, y0[1]); W = np.full(n_runs, y0[2]); P = np.full(n_runs, y0[3])
    V = y0[4]                                              # because dV/dt = F_f - Q = 0, we can set constant
    Q = op["VVD"] * op["V0"]
    r = op["recycle_fraction"] if mode == "recycle" else 0.0

    Xs = np.empty((n_steps + 1, n_runs)); Xs[0] = n / omega
    for k in range(n_steps):
        X = n / omega
        mu_g, mu_d, mu_X, q_S, q_W, q_P = kinetic_rates(X, S, W, par)

        # same flow rules as flows.py
        B = np.where(X >= op["X_set"], np.minimum(np.maximum(mu_X, 0) * V, Q), 0.0)
        H = Q - B; R = r * H; F_f = Q - R

        # random cell events (the only random part)
        births = rng.poisson(np.maximum(mu_g, 0) * n * dt) # to give fluctuation
        deaths = rng.binomial(n, np.clip(mu_d * dt, 0, 1)) # possiblity of 1 cell death (p = ud*deltaT)
        n = np.maximum(n + births - deaths, 0)
        bled = rng.binomial(n, np.clip(B / V * dt, 0, 1))
        n = n - bled

        # S, W, P: deterministic (ODE), driven by the random X
        S = np.maximum(S + dt * ((F_f * op["S_feed"] + R * op["eta_S"] * S - Q * S) / V - q_S * X), 0)
        W = np.maximum(W + dt * ((R * (1 - op["eta_W"]) * W - Q * W) / V + q_W * X), 0)
        P = P + dt * (-Q * P / V + q_P * X)

        Xs[k + 1] = n / omega # cell number to cell conc.
    return t, Xs


def noise_cv(t, Xs, t_start=10):
    """Coefficient of variation of X across runs (std / mean), averaged over t >= t_start."""
    ss = t >= t_start
    return float(np.mean(Xs[ss].std(axis=1) / Xs[ss].mean(axis=1)))