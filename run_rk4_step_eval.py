"""Purpose: check whether the RK4 step the model uses (h = 0.002 day,
N = 10^4) is small enough.

Output: cho_results/fig_convergence.png   left, X(t) where the bleed switches
        on for each step size; right, relative error at day 20 vs step size

Notes:  about 2 min, nearly all of it the N = 10^6 reference run. The script
        prints a table and marks the step the code uses; it does not pick a
        step for you. The error falls slower than fourth order because the
        bleed controller switches at X = X_set, which makes the right-hand
        side discontinuous.
"""
from cho.plots import plot_convergence
from cho.solver import simulate
from cho.verification import convergence_rk4

MODE = "perfusion"
H_CODE = 2e-3                              # step used in the model code (N = 10^4)
H_LIST = [1e-1, 1e-2, H_CODE, 2e-4]        # N = 200, 2000, 10000, 100000
H_SHOW = [1e-1, 1e-2, H_CODE]              # step sizes drawn in the left panel
TOLERANCES = [1e-2, 1e-4]                  # reference lines on the plot
VARIABLES = ["X", "S", "W", "P"]           # state index 0..3 (V is constant)
N_REF = 1_000_000

# Reference: RK4 with N = 10^6 (full trajectory for the left panel, last row for errors)
t_ref, y_ref = simulate(MODE, N=N_REF)
ref = y_ref[-1]

# Errors at day 20 for each variable and step size
results = {name: convergence_rk4(MODE, H_LIST, ref, idx) for idx, name in enumerate(VARIABLES)}

# X(t) curves for the left panel
curves = {"ref": (t_ref[::20], y_ref[::20, 0])}       # thin out 10^6 points for plotting
for h in H_SHOW:
    t, y = simulate(MODE, N=round(20 / h))
    curves[h] = (t, y[:, 0])

# Table: one row per h, one column per variable
print("\n=== Perfusion (R = 0): relative error at day 20 vs reference (N = 10^6) ===")
print(f"{'h [day]':>9} {'N':>7} " + " ".join(f"{n:>9}" for n in VARIABLES))
for k, h in enumerate(H_LIST):
    N = results["X"][k][1]
    errs = " ".join(f"{results[n][k][2]:9.1e}" for n in VARIABLES)
    mark = "  <- code setting" if h == H_CODE else ""
    print(f"{h:9.0e} {N:7d} {errs}{mark}")

path = plot_convergence(results, H_CODE, TOLERANCES, "fig_convergence.png",
                        curves=curves, n_ref=N_REF, zoom=(2.9, 3.5),
                        ylim=(38.5, 40.6))
print(f"\nSaved: {path}")