"""Improvement of each recycle case vs conventional perfusion.

KPIs are taken over WINDOW, the whole run by default.

Usage:  python run_cases.py      (about 3 s)
"""
from cho.metrics import WINDOW, window_label
from cho.plots import plot_case_comparison
from cho.sensitivity import compare_to_conventional

CASES = {
    "Case 1\nbase":          {},
    "Case 2\nηS=80%":        {"eta_S": 0.8},
    "Case 3\nηW=90%":        {"eta_W": 0.9},
    "Case 4\nηS=80%, ηW=90%": {"eta_S": 0.8, "eta_W": 0.9},
}

conv, res = compare_to_conventional(CASES, window=WINDOW)
print(f"\n=== Improvement vs conventional perfusion ({window_label(WINDOW)}) ===")
print(f"{'case':>30} {'productivity':>13} {'efficiency':>11}")
print(f"{'Conventional':>30} {conv['productivity']:13.4f} {conv['efficiency']:11.4f}")
for name, (k, d) in res.items():
    print(f"{name:>30} {k['productivity']:7.4f} ({d['productivity']:+5.1f}%) "
          f"{k['efficiency']:.4f} ({d['efficiency']:+5.1f}%)")

plot_case_comparison(conv, {name: k for name, (k, _) in res.items()},
                     "fig_cases.png", window=WINDOW)
print("\nSaved: fig_cases.png")