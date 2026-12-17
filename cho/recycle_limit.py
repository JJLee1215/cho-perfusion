"""How far can the recycle ratio r be pushed before the product is lost?

Recycling replaces fresh medium with returned harvest, which saves medium but
also returns lactate and dilutes the feed, so the harvested mAb falls as r
grows. This module sweeps r, compares every ratio with conventional perfusion
(r = 0) computed on the same time grid, and reports the largest r that stays
within a given productivity loss.

Prices are optional and never assumed. With them, the incremental value of
recycling is

    value = (medium cost - return cost) * medium saved - product value * mAb lost

all per run, in whatever currency the three prices are given in.
"""
import numpy as np

from .metrics import WINDOW
from .parameters import OP, PAR, Y0
from .scenario_solver import H_STEP, simulate_scenarios

# 0 to 0.95 in steps of 0.001: fine enough to read the limit off the table.
DEFAULT_RATIOS = np.round(np.arange(0, 951) / 1000, 3)

COLUMNS = ["r", "M_harvest_g", "M_fresh_L", "productivity_g_L_day",
           "efficiency_g_L", "loss_pct", "saved_L", "lost_g",
           "break_even_L_per_g", "feasible"]


def recycle_sweep(ratios=DEFAULT_RATIOS, h=H_STEP, loss_limit=0.05,
                  prices=None, cap=None, window=WINDOW,
                  y0=Y0, op=OP, par=PAR, T_final=20.0):
    """Sweep r and return (columns, rows, summary).

    ratios      recycle ratios to try; r = 0 is added if missing, because it
                is the reference every other ratio is compared with
    loss_limit  largest tolerated relative drop in harvested mAb (0.05 = 5 %)
    prices      optional (medium cost/L, return cost/L, product value/g)
    cap         optional largest tolerated value of product lost per run;
                needs prices
    """
    if prices is None and cap is not None:
        raise ValueError("A cap on the product lost needs prices.")
    r = np.unique(np.concatenate(([0.0], np.atleast_1d(ratios).astype(float))))

    _, kpi, _ = simulate_scenarios(r=r, h=h, window=window, y0=y0, op=op,
                                   par=par, T_final=T_final)
    harvest, fresh = kpi["M_harvest"], kpi["M_fresh"]
    base = int(np.argmin(r))                       # r = 0, the reference run

    loss = 1.0 - harvest / harvest[base]           # relative product lost
    saved = fresh[base] - fresh                    # fresh medium saved [L]
    lost = harvest[base] - harvest                 # mAb lost [g]
    feasible = loss < loss_limit

    # Litres of medium that must be saved to pay for one gram of mAb lost.
    break_even = np.divide(saved, lost, out=np.full_like(saved, np.nan), where=lost > 0)

    columns = list(COLUMNS)
    data = [r, harvest, fresh, kpi["productivity"], kpi["efficiency"],
            100 * loss, saved, lost, break_even, feasible]

    value = None
    if prices is not None:
        medium_cost, return_cost, product_value = prices
        value = (medium_cost - return_cost) * saved - product_value * lost
        if cap is not None:
            feasible = feasible & (product_value * lost <= cap)
            data[-1] = feasible
        columns.append("incremental_value")
        data.append(value)

    rows = list(zip(*data))
    summary = {
        "h": h,
        "window": tuple(window),
        "loss_limit": loss_limit,
        "reference_harvest_g": float(harvest[base]),
        "reference_fresh_L": float(fresh[base]),
        "limit_r": float(r[feasible].max()) if feasible.any() else float("nan"),
        "limit_index": int(np.argmax(np.where(feasible, r, -np.inf))) if feasible.any() else -1,
    }
    if feasible.any():
        i = summary["limit_index"]
        summary.update(limit_saved_L=float(saved[i]), limit_lost_g=float(lost[i]),
                       limit_loss_pct=float(100 * loss[i]),
                       limit_break_even_L_per_g=float(break_even[i]))
    if value is not None and feasible.any():
        best = int(np.argmax(np.where(feasible, value, -np.inf)))
        summary.update(best_value_r=float(r[best]), best_value=float(value[best]))
    return columns, rows, summary


def print_summary(summary):
    t1, t2 = summary["window"]
    print(f"\n=== Recycle limit (h = {summary['h']:g} day, KPI window day {t1:g}-{t2:g}) ===")
    print(f"  Conventional perfusion (r = 0): {summary['reference_harvest_g']:.4f} g mAb "
          f"from {summary['reference_fresh_L']:.4f} L fresh medium")
    if not np.isfinite(summary["limit_r"]):
        print("  No ratio stays within the loss limit.")
        return
    print(f"  Largest r within {100 * summary['loss_limit']:.0f}% product loss = "
          f"{summary['limit_r']:.3f}")
    print(f"    product lost   = {summary['limit_lost_g']:.4f} g "
          f"({summary['limit_loss_pct']:.2f}%)")
    print(f"    medium saved   = {summary['limit_saved_L']:.4f} L")
    print(f"    break-even     = {summary['limit_break_even_L_per_g']:.1f} L medium per g mAb")
    if "best_value" in summary:
        print(f"  Best incremental value at r = {summary['best_value_r']:.3f}: "
              f"{summary['best_value']:.4f}")
