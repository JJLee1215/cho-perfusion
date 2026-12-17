"""Run perfusion and recycle modes, print the comparison, save figures.

Usage:  python main.py
Verification against fed-batch:  python verify.py
"""
from cho.metrics import performance, print_performance
from cho.parameters import OP
from cho.plots import plot_performance, plot_perfusion_vs_recycle
from cho.solver import simulate

# 1. Simulate
t_pf, y_pf = simulate("perfusion")
t_rc, y_rc = simulate("recycle")

# 2. Performance comparison
m_pf = performance(t_pf, y_pf, OP)
m_rc = performance(t_rc, y_rc, OP)

print("\nPERFUSION PERFORMANCE COMPARISON")
print("--------------------------------")
print_performance("Conventional perfusion", m_pf)
print()
print_performance("Perfusion with medium recycling", m_rc)
improvement = (m_rc["efficiency"] - m_pf["efficiency"]) / m_pf["efficiency"] * 100
print(f"\nImprovement in medium efficiency = {improvement:.2f}%")

# 3. Figures
plot_perfusion_vs_recycle(t_pf, y_pf, t_rc, y_rc, OP["X_set"], "fig2_perfusion_vs_recycle.png")
plot_performance(m_pf, m_rc, "fig3_performance.png")