"""Performance metrics from a finished run."""

import numpy as np                       # noqa: E402
from .kinetics import kinetic_rates      # noqa: E402


def performance(t, y, op):
    """Harvested mAb [g], fresh medium [L], productivity [g/L/day], efficiency [g/L]."""
    m_harvest, m_fresh = y[-1, 5], y[-1, 6]
    return {
        "harvest": m_harvest,
        "fresh": m_fresh,
        "productivity": m_harvest / (op["V0"] * t[-1]),
        "efficiency": m_harvest / m_fresh if m_fresh > 0 else float("nan"),
    }


def print_performance(name, m):
    print(f"{name}:")
    print(f"  Product harvested = {m['harvest']:.4f} g")
    print(f"  Fresh medium      = {m['fresh']:.4f} L")
    print(f"  Productivity      = {m['productivity']:.4f} g/L/day")
    print(f"  Medium efficiency = {m['efficiency']:.4f} g/L")



# ------------------------------------------------------------
# Late-window KPIs (days t1..t2, after the start-up transient)
# ------------------------------------------------------------
KPI_NAMES = ["productivity", "efficiency", "glucose_yield", "X_avg", "S_avg", "W_avg", "P_avg"]


def late_window_kpis(t, y, op, par, t1=16, t2=20):
    """KPIs over the late window t1..t2.

    productivity  [g/L/day]  harvested P / (V0 * window length)
    efficiency    [g/L]      harvested P / fresh medium used
    glucose_yield [g/g]      harvested P / glucose consumed by cells
    X/S/W/P_avg              time averages over the window
    Harvest and fresh medium come from the cumulative states (columns 5, 6).
    """
    i1, i2 = np.searchsorted(t, t1), np.searchsorted(t, t2)
    w = slice(i1, i2 + 1)
    dM_h = y[i2, 5] - y[i1, 5]                       # integral of H*P
    dM_f = y[i2, 6] - y[i1, 6]                       # integral of F_fresh

    # glucose consumed by cells: integral of q_S * X * V
    qS = np.array([kinetic_rates(X, S, W, par)[3] for X, S, W in y[w, :3]])
    glc = np.trapezoid(qS * y[w, 0] * y[w, 4], t[w])

    avg = lambda c: np.trapezoid(y[w, c], t[w]) / (t2 - t1)
    return {
        "productivity": dM_h / (op["V0"] * (t2 - t1)),
        "efficiency": dM_h / dM_f if dM_f > 0 else np.nan,
        "glucose_yield": dM_h / glc if glc > 0 else np.nan,
        "X_avg": avg(0), "S_avg": avg(1), "W_avg": avg(2), "P_avg": avg(3),
    }    