"""Purpose: compare conventional perfusion (r = 0) with medium recycling.

Output: cho_results/fig_perfusion_vs_recycle.png   X, S, W, P over 20 days
        cho_results/fig_performance.png            productivity, medium efficiency

Notes:  about 4 s. The headline result of the project: recycling returns part
        of the harvest instead of fresh medium, which costs a little
        productivity and saves a lot of medium. KPIs are taken over WINDOW,
        the whole run by default. The model itself is verified by
        run_comparison_perf_fed.py.
"""
from cho.metrics import WINDOW, window_kpis, window_label
from cho.parameters import OP, PAR
from cho.plots import plot_case_comparison, plot_perfusion_vs_recycle
from cho.solver import simulate


def print_performance(name, m):
    print(f"{name}:")
    print(f"  Product harvested = {m['M_harvest']:.4f} g")
    print(f"  Fresh medium      = {m['M_fresh']:.4f} L")
    print(f"  Productivity      = {m['productivity']:.4f} g/L/day")
    print(f"  Medium efficiency = {m['efficiency']:.4f} g/L")


# 1. Simulate
t_pf, y_pf = simulate("perfusion")
t_rc, y_rc = simulate("recycle")

# 2. Performance comparison
m_pf = window_kpis(t_pf, y_pf, OP, PAR, *WINDOW)
m_rc = window_kpis(t_rc, y_rc, OP, PAR, *WINDOW)

print(f"\nPERFUSION PERFORMANCE COMPARISON ({window_label(WINDOW)})")
print("--------------------------------")
print_performance("Conventional perfusion", m_pf)
print()
print_performance("Perfusion with medium recycling", m_rc)
improvement = (m_rc["efficiency"] - m_pf["efficiency"]) / m_pf["efficiency"] * 100
print(f"\nImprovement in medium efficiency = {improvement:.2f}%")

# 3. Figures
p1 = plot_perfusion_vs_recycle(t_pf, y_pf, t_rc, y_rc, OP["X_set"],
                               "fig_perfusion_vs_recycle.png")
p2 = plot_case_comparison(m_pf, {"Perfusion\n+ recycle": m_rc},
                          "fig_performance.png", window=WINDOW)
print(f"\nSaved: {p1}, {p2}")