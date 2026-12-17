"""Compare two solutions of the same fed-batch problem."""
import numpy as np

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


# ------------------------------------------------------------
# Grid convergence: how many numerical points are enough?
# ------------------------------------------------------------
from .model import perfusion_recycle_odes          # noqa: E402
from .parameters import OP, PAR, Y0         # noqa: E402
from .solver import simulate, solve_lsoda   # noqa: E402


def reference_final(mode, T_final=20):
    """'Exact' final state used as the reference.

    fed-batch limit (smooth): LSODA with a very tight tolerance.
    recycle: the bleed switches on/off at X = X_set (discontinuous right-hand
    side), which makes LSODA crawl at tight tolerance, so the reference is RK4
    with a very fine step (N = 10^6, h = 2e-5 day, about 30 s).
    """
    if mode == "recycle" or mode == "perfusion":
        return simulate(mode, N=1_000_000, T_final=T_final)[1][-1]
    t = np.array([0.0, T_final])
    return solve_lsoda(perfusion_recycle_odes, t, Y0, (mode, OP, PAR), rtol=1e-12, atol=1e-14)[-1]


def convergence_rk4(mode, h_list, ref, idx, T_final=20):
    """RK4 with fixed step h. Returns rows (h, N, rel. error of y[idx] at T, ok)."""
    rows = []
    for h in h_list:
        N = int(round(T_final / h))
        t, y = simulate(mode, N=N, T_final=T_final, check_negative=False)
        ok = len(y) == N + 1
        err = abs(y[-1, idx] - ref[idx]) / abs(ref[idx]) if ok else np.nan
        rows.append((h, N, err, ok))
    return rows


def convergence_lsoda(mode, rtol_list, ref, idx, T_final=20):
    """LSODA with tolerance rtol. Returns rows (rtol, function evaluations, rel. error)."""
    rows = []
    t = np.array([0.0, T_final])
    for rtol in rtol_list:
        y, nfev = solve_lsoda(perfusion_recycle_odes, t, Y0, (mode, OP, PAR),
                              rtol=rtol, atol=rtol * 1e-3, return_nfev=True)
        rows.append((rtol, nfev, abs(y[-1, idx] - ref[idx]) / abs(ref[idx])))
    return rows