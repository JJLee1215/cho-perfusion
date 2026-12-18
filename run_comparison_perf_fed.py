"""Verification: our perfusion model in the no-outflow limit vs an
independently written fed-batch model.

Usage:  python run_comparison_perf_fed.py
"""
from cho.plots import plot_fedbatch_check
from cho.solver import simulate, simulate_fedbatch_ref
from cho.verification import amounts_to_conc, compare, print_comparison

# 1. Our general model with B = H = R = 0, solved with RK4 (concentrations)
t, y_model = simulate("fedbatch")

# 2. Independent fed-batch model, solved with LSODA (amounts -> concentrations)
t_ref, z_ref = simulate_fedbatch_ref()
y_ref = amounts_to_conc(z_ref)

# 3. Compare and plot
result = compare(y_model, y_ref)
print("\nFED-BATCH LIMIT VERIFICATION")
print_comparison(result)
path = plot_fedbatch_check(t, y_model, y_ref, result, "fig_verify_fedbatch.png")
print(f"\nSaved: {path}")