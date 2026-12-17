"""Mass balances: d/dt of [X, S, W, P, V, M_harvest, M_fresh].

    kinetics.py (rates per cell) --,
                                    >-- model.py (dy/dt) --> solver.py (RK4)
    flows.py    (stream rates) ----'

This module only assembles the balances: the rates come from kinetics.py and
the streams from flows.py, and solver.py integrates what is returned here.
"""

import numpy as np
from .flows import flow_rates
from .kinetics import kinetic_rates


def perfusion_recycle_odes(t, y, mode, op, par):
    """d/dt of [X, S, W, P, V, M_harvest, M_fresh] for one operating mode.

    The reactor is perfusion with cell retention; `mode` selects how the
    streams are set (see flows.py): "perfusion", "recycle", or "fedbatch",
    the no-outflow limit of the same reactor that run_comparison_perf_fed.py checks against an
    independently written model.

    Balances are written on amounts (concentration x volume) and converted
    back to concentrations, so a changing volume dilutes correctly.
    """
    X, S, W, P, V, M_harvest, M_fresh = y
    V = max(V, 1e-12)  # avoid division by zero

    mu_g, mu_d, mu_X, q_S, q_W, q_P = kinetic_rates(X, S, W, par)
    F_fresh, F_out, B, H, R = flow_rates(y, mode, op, par)

    # Recycled medium: glucose recovered, lactate partly removed, no cells or mAb
    S_R = op["eta_S"] * max(S, 0.0)
    W_R = (1.0 - op["eta_W"]) * max(W, 0.0)
    P_R = 0.0

    # Balances on amounts (concentration x volume)
    dV  = F_fresh + R - F_out
    dMX = mu_X * X * V - B * X                       # only bleed removes cells
    dMS = F_fresh * op["S_feed"] + R * S_R - F_out * S - q_S * X * V
    dMW = R * W_R - F_out * W + q_W * X * V
    dMP = R * P_R - F_out * P + q_P * X * V

    # Amount -> concentration: dC/dt = (d(CV)/dt - C dV/dt) / V
    dX = (dMX - X * dV) / V
    dS = (dMS - S * dV) / V
    dW = (dMW - W * dV) / V
    dP = (dMP - P * dV) / V

    dM_harvest = H * P   # mAb lost in bleed is not counted
    dM_fresh = F_fresh

    return np.array([dX, dS, dW, dP, dV, dM_harvest, dM_fresh])



def fedbatch_odes(t, z, op, par):
    """Independent fed-batch model, used only for verification.

    Written separately from perfusion_recycle_odes():
      - does NOT call flow_rates() (no modes, no bleed/harvest/recycle logic)
      - states are AMOUNTS, not concentrations: z = [XV, SV, WV, PV, V]
    Only kinetic_rates() is shared (kinetics are validated separately against
    experiments).

    Fed-batch: constant fresh feed F_f, no outflow.
        d(XV)/dt = mu_X * X * V
        d(SV)/dt = F_f * S_f - q_S * X * V
        d(WV)/dt = q_W * X * V
        d(PV)/dt = q_P * X * V
        dV/dt    = F_f
    """
    XV, SV, WV, PV, V = z

    # Amounts -> concentrations, only to evaluate the kinetics
    X, S, W, P = XV / V, SV / V, WV / V, PV / V
    mu_g, mu_d, mu_X, q_S, q_W, q_P = kinetic_rates(X, S, W, par)

    F_f = op["F_feed_fb"]   # fed-batch feed rate [L/day]

    dXV = mu_X * XV
    dSV = F_f * op["S_feed"] - q_S * XV
    dWV = q_W * XV
    dPV = q_P * XV
    dV  = F_f

    return np.array([dXV, dSV, dWV, dPV, dV])