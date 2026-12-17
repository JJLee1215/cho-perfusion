"""
Classical fourth-order Runge-Kutta and a simulate() wrapper.
"""

import numpy as np
from scipy.integrate import solve_ivp
from .model import perfusion_recycle_odes, fedbatch_odes
from .parameters import OP, PAR, Y0


def rk4(f, t, y0, args, check_negative=True):
    """Integrate dy/dt = f(t, y, *args) on the uniform grid t.
    check_negative=False: stop quietly (return rows so far) instead of raising."""
    y = np.zeros((len(t), len(y0)))
    y[0] = y0
    h = t[1] - t[0]

    for n in range(len(t) - 1):
        tn, yn = t[n], y[n]
        k1 = f(tn,         yn,              *args)
        k2 = f(tn + h / 2, yn + h * k1 / 2, *args)
        k3 = f(tn + h / 2, yn + h * k2 / 2, *args)
        k4 = f(tn + h,     yn + h * k3,     *args)
        y[n + 1] = yn + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

        if np.any(y[n + 1, :5] < -1e-8) or not np.all(np.isfinite(y[n + 1])):
            if not check_negative:
                return y[:n + 2]
            raise ValueError("Negative concentration or volume detected. "
                             "Reduce the RK4 time step or review the kinetics.")
    return y


def simulate(mode, y0=Y0, op=OP, par=PAR, T_final=20, N=10000, check_negative=True):
    """Run one operating mode. Returns time grid t and states y (N+1 x 7)."""
    t = np.linspace(0, T_final, N + 1)
    return t, rk4(perfusion_recycle_odes, t, y0, (mode, op, par), check_negative)


def solve_lsoda(f, t, y0, args, rtol=1e-11, atol=1e-12, return_nfev=False):
    """Integrate dy/dt = f(t, y, *args) with scipy's LSODA (adaptive step).

    Used as an independent reference solver for verification.
    Returns y on the same grid t, shaped like rk4(): (len(t), len(y0)).
    """
    sol = solve_ivp(f, (t[0], t[-1]), y0, method="LSODA",
                    t_eval=t, args=args, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"LSODA failed: {sol.message}")
    return (sol.y.T, sol.nfev) if return_nfev else sol.y.T


def simulate_fedbatch_ref(y0=Y0, op=OP, par=PAR, T_final=20, N=10000):
    """Independent fed-batch reference: fedbatch_odes() solved with LSODA.

    y0 is given in concentrations (same Y0 as simulate()) and converted to
    amounts here. Returns t and z = [XV, SV, WV, PV, V] (amounts).
    """
    t = np.linspace(0, T_final, N + 1)

    X0, S0, W0, P0, V0 = y0[:5]
    z0 = np.array([X0 * V0, S0 * V0, W0 * V0, P0 * V0, V0])   # conc -> amount

    return t, solve_lsoda(fedbatch_odes, t, z0, (op, par))
