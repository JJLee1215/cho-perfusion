"""Performance metrics from a finished run.

A run gives t and y, 10001 rows of concentrations; these functions turn that
into the handful of numbers the operating modes are compared on.

    >>> t, y = simulate("recycle")                  # doctest: +SKIP
    >>> window_kpis(t, y, OP, PAR)                  # doctest: +SKIP
    {'productivity':   0.336674,   # g mAb / L reactor / day
     'efficiency':     0.298074,   # g mAb / L fresh medium
     'glucose_yield':  0.021365,   # g mAb / g glucose
     'X_avg':         37.055156,   # 10^9 cells/L, averaged over the window
     'S_avg':          6.045863,   # g/L glucose
     'W_avg':          5.251208,   # g/L lactate
     'P_avg':          0.196253,   # g/L mAb
     'M_harvest':      6.733480,   # g mAb harvested in the window
     'M_fresh':       22.589929,   # L fresh medium used
     'M_glucose':    315.170401}   # g glucose consumed by the cells

Every number belongs to a time window, so the window travels with them:
window_label() writes it into print-outs and figure labels. The same run
over days 16-20 gives productivity 0.365127 instead of 0.336674, because
the first days are spent growing from X = 10 to the X_set of 40.
"""

import numpy as np                      
from .kinetics import kinetic_rates 


KPI_NAMES = ["productivity", "efficiency", "glucose_yield", "X_avg", "S_avg", "W_avg", "P_avg"]

# Default window: the whole run, which is what perfusion_study.py reports.
# Pass t1/t2 (or window=...) to use a late window such as (16, 20) instead.
WINDOW = (0.0, 20.0)


def window_label(window=WINDOW):
    """'day 0-20' - for print-outs and figure labels."""
    t1, t2 = window
    return f"day {t1:g}-{t2:g}"


def window_kpis(t, y, op, par, t1=WINDOW[0], t2=WINDOW[1]):
    """KPIs over the window t1..t2 (default: the whole run).

    productivity  [g/L/day]  harvested P / (V0 * window length)
    efficiency    [g/L]      harvested P / fresh medium used
    glucose_yield [g/g]      harvested P / glucose consumed by cells
    X/S/W/P_avg              time averages over the window
    M_harvest [g], M_fresh [L], M_glucose [g]   totals over the window

    Harvest and fresh medium come from the cumulative states (columns 5, 6),
    so the default window just reads the last row. scenario_solver.scenario_kpis()
    returns the same keys, one array per run.
    """
    if not t[0] <= t1 < t2 <= t[-1]:
        raise ValueError(f"Window {(t1, t2)} does not fit the run "
                         f"(day {t[0]:g} to {t[-1]:g}).")
    i1, i2 = np.searchsorted(t, t1), np.searchsorted(t, t2)
    w = slice(i1, i2 + 1)
    harvest = y[i2, 5] - y[i1, 5]                    # integral of H*P
    fresh = y[i2, 6] - y[i1, 6]                      # integral of F_fresh

    # glucose consumed by cells: integral of q_S * X * V
    qS = np.array([kinetic_rates(X, S, W, par)[3] for X, S, W in y[w, :3]])
    glucose = np.trapezoid(qS * y[w, 0] * y[w, 4], t[w])

    avg = lambda c: np.trapezoid(y[w, c], t[w]) / (t2 - t1)
    return {
        "productivity": harvest / (op["V0"] * (t2 - t1)),
        "efficiency": harvest / fresh if fresh > 0 else np.nan,
        "glucose_yield": harvest / glucose if glucose > 0 else np.nan,
        "X_avg": avg(0), "S_avg": avg(1), "W_avg": avg(2), "P_avg": avg(3),
        "M_harvest": harvest, "M_fresh": fresh, "M_glucose": glucose,
    }
