"""Structural check: can the lactate kinetics ever produce net lactate?

Usage:  python check_lactate.py
"""
from cho.diagnostics import max_qW_bracket
from cho.parameters import PAR

prod, uptake, bracket = max_qW_bracket(PAR)
print("q_W = mu_XW * [ (Y_W_S/Y_X_S)*(mu_XS/mu_max_S) - 1/Y_X_W ],  0 <= mu_XS/mu_max_S <= 1")
print(f"  largest production term  Y_W_S/Y_X_S = {prod:.4f}")
print(f"  uptake term              1/Y_X_W     = {uptake:.4f}")
print(f"  largest bracket value                = {bracket:+.4f}")
if bracket < 0:
    print("=> q_W <= 0 for all S, W >= 0: W can only decrease (no net lactate production).")
    print("   Compare with the reference model (Zhao), where simulated W rises to ~2.7 g/L.")
else:
    print("=> net lactate production is possible.")