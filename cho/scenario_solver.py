"""Many constant-volume scenarios in one vectorized RK4 integration.

    INPUT                           OUTPUT
    PAR, OP, Y0      (parameters.py)      z     final state per run (runs, 11)
    rates per cell   (kinetics.py)   -->  kpi   KPI arrays over the window
    r, eta_S, eta_W, volume, window       hist  X/S/W/P trajectories (optional)
                     (the caller)

    callers:  recycle_limit.py   -> sweeps r and finds the largest feasible one
              check_scenarios.py -> checks these results against solver.simulate()

Everything is passed in and returned as arrays; nothing is read from or
written to disk here.

solver.simulate() runs one scenario at a time, which is what the model
studies need but too slow for a sweep over hundreds of recycle ratios
(about 1.8 s per run, so a 950-point sweep would take half an hour). Here
every scenario advances in lockstep on the same time grid, which turns that
sweep into about 20 s.

The right-hand side is the perfusion/recycle balance of model.py written per
unit volume, valid while the volume is constant (F_fresh + R = F_out), i.e.
for the "perfusion" and "recycle" modes. Fed-batch changes the volume and is
not covered here; use solver.simulate("fedbatch") for that.
check_scenarios.py verifies that both routes agree.

State per run (11 columns):
    0..3   X, S, W, P              concentrations
    4      M_harvest [g]           cumulative harvested mAb
    5      M_fresh   [L]           cumulative fresh medium
    6      M_glucose [g]           cumulative glucose consumed by cells
    7..10  time integrals of X, S, W, P  (for the window averages)

`par` and `op` may hold arrays instead of scalars to vary a parameter per
run; values are always read by name, never by position.
"""
import numpy as np

from .kinetics import kinetic_rates
from .metrics import WINDOW
from .parameters import OP, PAR, Y0

N_STATE = 11
H_STEP = 2e-3          # same step as solver.simulate(N=10000) over 20 days


def _rhs(z, r, eta_S, eta_W, volume, op, par):
    """d/dt of the 11 states, one row per run."""
    X, S, W, P = z[:, 0], z[:, 1], z[:, 2], z[:, 3]
    mu_g, mu_d, mu_X, q_S, q_W, q_P = kinetic_rates(X, S, W, par)

    # Flows per unit volume [1/day]. Multiply by V for the L/day of flows.py:
    # B/V = min(max(mu_X, 0), VVD) because B = min(max(mu_X, 0) * V, VVD * V0).
    vvd = op["VVD"]
    bleed = np.where(X >= op["X_set"], np.clip(mu_X, 0.0, vvd), 0.0)
    harvest = vvd - bleed                      # H / V, cell-free
    recycle = r * harvest                      # R / V
    fresh = vvd - recycle                      # F_fresh / V

    return np.column_stack((
        (mu_X - bleed) * X,
        fresh * op["S_feed"] + recycle * eta_S * S - vvd * S - q_S * X,
        recycle * (1.0 - eta_W) * W - vvd * W + q_W * X,
        q_P * X - vvd * P,
        harvest * P * volume,                  # dM_harvest [g/day]
        fresh * volume,                        # dM_fresh   [L/day]
        q_S * X * volume,                      # dM_glucose [g/day]
        X, S, W, P))                           # time integrals


def _grid_index(t, h, T_final, name):
    i = int(round(t / h))
    if not np.isclose(i * h, t) or not 0 <= t <= T_final:
        raise ValueError(f"{name} = {t} is not a point of the time grid (h = {h}).")
    return i


def simulate_scenarios(r=0.0, h=H_STEP, eta_S=None, eta_W=None, volume=None,
                       y0=Y0, op=OP, par=PAR, T_final=20.0, window=WINDOW,
                       keep=0):
    """Integrate every scenario and return (z, kpi, hist).

    r, eta_S, eta_W and volume may each be a scalar or an array; they are
    broadcast to a common number of runs. eta_S, eta_W and volume default to
    op["eta_S"], op["eta_W"] and op["V0"]. r = 0 is conventional perfusion.

    z     final state, shape (runs, 11)
    kpi   dict of KPI arrays over `window`, keys as in metrics.KPI_NAMES,
          plus the cumulative M_harvest, M_fresh and M_glucose of the window
    hist  (steps + 1, keep, 4) trajectories of X, S, W, P for the first
          `keep` runs
    """
    eta_S = op["eta_S"] if eta_S is None else eta_S
    eta_W = op["eta_W"] if eta_W is None else eta_W
    volume = op["V0"] if volume is None else volume

    n = max(np.size(a) for a in (r, eta_S, eta_W, volume))
    r, eta_S, eta_W, volume = (np.broadcast_to(np.asarray(a, float), (n,))
                               for a in (r, eta_S, eta_W, volume))
    for name, fraction in (("r", r), ("eta_S", eta_S), ("eta_W", eta_W)):
        if np.any((fraction < 0) | (fraction > 1)):
            raise ValueError(f"{name} must be in [0, 1].")
    if np.any(volume <= 0):
        raise ValueError("Working volume must be positive.")

    steps = int(round(T_final / h))
    if not np.isclose(steps * h, T_final):
        raise ValueError(f"T_final = {T_final} is not a whole number of steps of h = {h}.")
    t1, t2 = window
    i1 = _grid_index(t1, h, T_final, "window start")
    i2 = _grid_index(t2, h, T_final, "window end")
    if i1 >= i2:
        raise ValueError(f"Empty window: {window}.")

    z = np.zeros((n, N_STATE))
    z[:, :4] = np.asarray(y0, float)[:4]
    args = (r, eta_S, eta_W, volume, op, par)

    keep = min(keep, n)
    hist = np.empty((steps + 1, keep, 4))
    hist[0] = z[:keep, :4]
    cum = np.zeros((2, n, N_STATE - 4))
    if i1 == 0:
        cum[0] = z[:, 4:]

    for k in range(steps):
        k1 = _rhs(z, *args)
        k2 = _rhs(z + h * k1 / 2, *args)
        k3 = _rhs(z + h * k2 / 2, *args)
        k4 = _rhs(z + h * k3, *args)
        z = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

        if np.any(z[:, :4] < -1e-8) or not np.all(np.isfinite(z)):
            bad = np.argmax(np.any(z[:, :4] < -1e-8, axis=1) | ~np.isfinite(z).all(axis=1))
            raise ValueError(
                f"Negative concentration at day {(k + 1) * h:g} in run {bad} "
                f"(r = {r[bad]:g}). Reduce the RK4 time step or review the kinetics.")
        if keep:
            hist[k + 1] = z[:keep, :4]
        if k + 1 == i1:
            cum[0] = z[:, 4:]
        if k + 1 == i2:
            cum[1] = z[:, 4:]

    return z, scenario_kpis(cum, volume, window), hist


def scenario_kpis(cum, volume, window=WINDOW):
    """KPIs from the cumulative states at the two edges of the window.

    Same definitions as metrics.window_kpis(), evaluated for every run at
    once. cum has shape (2, runs, 7): M_harvest, M_fresh, M_glucose and the
    time integrals of X, S, W, P.
    """
    t1, t2 = window
    span = t2 - t1
    harvest, fresh, glucose, iX, iS, iW, iP = (cum[1] - cum[0]).T
    safe = lambda a, b: np.divide(a, b, out=np.full_like(a, np.nan), where=b > 0)
    return {
        "productivity": harvest / (volume * span),
        "efficiency": safe(harvest, fresh),
        "glucose_yield": safe(harvest, glucose),
        "X_avg": iX / span, "S_avg": iS / span,
        "W_avg": iW / span, "P_avg": iP / span,
        "M_harvest": harvest, "M_fresh": fresh, "M_glucose": glucose,
    }
