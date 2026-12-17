"""
Compare two solutions of the same problem.

run_comparison_perf_fed.py
    perfusion model with no outflow  vs  independent fed-batch model solved
    with LSODA                       ->  compare(), print_comparison()
run_rk4_step_eval.py
    RK4 at several step sizes        vs  RK4 with N = 10^6
                                     ->  convergence_rk4()
"""
import numpy as np

from .solver import simulate

NAMES = ["X", "S", "W", "P", "V"]


def amounts_to_conc(z):
    """[XV, SV, WV, PV, V] -> [X, S, W, P, V]."""
    V = z[:, 4:5]
    return np.hstack([z[:, :4] / V, V])


def compare(y_a, y_b, names=NAMES):
    """Max absolute and relative difference per variable (first 5 columns).
    y_b is the reference."""
    diff = np.abs(y_a[:, :5] - y_b[:, :5])
    rel = diff / np.maximum(np.abs(y_b[:, :5]), 1e-12)
    return {n: (diff[:, i].max(), rel[:, i].max()) for i, n in enumerate(names)}


def print_comparison(result):
    print(f"{'var':>4} {'max abs diff':>14} {'max rel diff':>14}")
    for n, (a, r) in result.items():
        print(f"{n:>4} {a:14.2e} {r:14.2e}")


def convergence_rk4(mode, h_list, ref, idx, T_final=20):
    """RK4 with fixed step h. Returns rows (h, N, rel. error of y[idx] at T, ok).

    `ref` is the reference final state, computed by the caller with a very
    fine step: the bleed switches on and off at X = X_set, so the right-hand
    side is discontinuous and an adaptive solver crawls at tight tolerance.
    """
    rows = []
    for h in h_list:
        N = int(round(T_final / h))
        t, y = simulate(mode, N=N, T_final=T_final, check_negative=False)
        ok = len(y) == N + 1
        err = abs(y[-1, idx] - ref[idx]) / abs(ref[idx]) if ok else np.nan
        rows.append((h, N, err, ok))
    return rows
