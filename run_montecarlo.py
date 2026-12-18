"""Purpose: compare the deterministic RK4 solution with a stochastic
(tau-leaping) model of the same perfusion run.

Output: cho_results/fig_montecarlo.png   left, single MC runs with their mean
        and RK4; right, noise (CV) against the number of cells

Notes:  about 30 s. Only X is compared: cell division, death and bleed are the
        only random events, while S, W and P are computed deterministically
        from X and simply follow its fluctuations (see cho/stochastic.py). The
        reactor is shrunk to 10^2-10^5 cells to make the noise visible; the CV
        falls as 1/sqrt(cells), so a real reactor is effectively deterministic.
"""
import numpy as np

from cho.plots import plot_mc_vs_rk4
from cho.solver import simulate
from cho.stochastic import monte_carlo, noise_cv

MODE = "perfusion"                 # R = 0
OMEGAS = [2.5, 25, 250, 2500]      # cells per unit X -> ~10^2 ... 10^5 cells at X = 40
N_RUNS = 200
N_REAL = 4e10                      # cells in the real 1 L reactor (40 x 10^9 cells/L)

# 1. Deterministic answer (RK4)
t_rk, y_rk = simulate(MODE, N=10000)

# 2. Stochastic answers for several reactor sizes
cvs, n_cells, Xs_show = [], [], None
print(f"\n=== RK4 vs Monte Carlo ({MODE}, {N_RUNS} runs each) ===")
print(f"{'cells':>8} {'MC mean X(20)':>14} {'RK4 X(20)':>10} {'CV':>8}")
for omega in OMEGAS:
    t_mc, Xs = monte_carlo(MODE, omega=omega, n_runs=N_RUNS)
    cv = noise_cv(t_mc, Xs)
    cvs.append(cv); n_cells.append(40 * omega)
    if omega == 25:
        Xs_show = Xs
    print(f"{40 * omega:8.0f} {Xs[-1].mean():14.2f} {y_rk[-1, 0]:10.2f} {cv:8.4f}")

# 3. Noise scaling: CV ~ 1/sqrt(n)  (slope -0.5 on log-log)
n_cells, cvs = np.array(n_cells), np.array(cvs)
slope = np.polyfit(np.log10(n_cells), np.log10(cvs), 1)[0]
cv_real = cvs[-1] * np.sqrt(n_cells[-1] / N_REAL)
print(f"\nslope of log(CV) vs log(cells) = {slope:.2f}  (theory -0.5)")
print(f"predicted CV in the real reactor ({N_REAL:.0e} cells) = {cv_real:.1e}")

path = plot_mc_vs_rk4(t_rk, y_rk[:, 0], t_mc, Xs_show, n_cells, cvs, slope,
                      N_REAL, "fig_montecarlo.png")
print(f"\nSaved: {path}")