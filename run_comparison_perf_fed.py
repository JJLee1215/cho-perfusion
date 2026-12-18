"""Purpose: verify the model by running it with no outflow against an
independently written fed-batch model.

Output: cho_results/fig_verify_fedbatch.png   the two solutions overlaid,
        one panel per state, with the largest relative difference per panel

Notes:  about 4 s. Two things differ at once, so agreement checks both: the
        equations (the general balances with B = H = R = 0, in concentrations,
        against a standalone fed-batch model in amounts) and the integrator
        (our fixed-step RK4 against SciPy's LSODA). Only kinetic_rates() is
        shared between the two routes.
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