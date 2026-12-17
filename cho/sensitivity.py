"""One-at-a-time sensitivity analysis on windowed KPIs.

Every function takes `window` = (t1, t2) in days; the default is the whole
run (see metrics.WINDOW), matching perfusion_study.py. Pass (16, 20) for the
late window used by the earlier runs.

PAR, OP and Y0 are never modified: every case uses a copy ({**PAR, key: v}).
"""
import numpy as np

from .metrics import KPI_NAMES, WINDOW, window_kpis
from .parameters import OP, PAR, Y0
from .solver import simulate

IC_NAMES = ["X0", "S0", "W0", "P0", "V0"]
OP_KEYS = ["X_set", "VVD", "S_feed", "recycle_fraction"]


def run_case(mode="recycle", par=PAR, op=OP, y0=Y0, window=WINDOW):
    """Simulate one case and return its KPIs over `window` (default: whole run)."""
    t, y = simulate(mode, y0=y0, op=op, par=par)
    return window_kpis(t, y, op, par, *window)


def _rel(num, den):
    """num / den, or nan when the baseline KPI is zero (P_avg over an early
    window, W_avg with no lactate) and the ratio would be meaningless."""
    return num / den if den != 0 else np.nan


def _pct(k, base):
    return {n: _rel(100 * (k[n] - base[n]), base[n]) for n in KPI_NAMES}


def _one_at_a_time(nominal, run, frac, base):
    """Perturb each entry of `nominal` ({key: value}) by +/- frac.

    run(key, value) -> KPI dict comes from the caller, because parameters go
    into run_case() through par= and operating conditions through op=.
    Returns {key: {"plus": %change, "minus": %change, "S": normalized}}.
    """
    out = {}
    for key, val in nominal.items():
        kp = run(key, val * (1 + frac))
        km = run(key, val * (1 - frac))
        S = {n: _rel(kp[n] - km[n], 2 * frac * base[n]) for n in KPI_NAMES}
        out[key] = {"plus": _pct(kp, base), "minus": _pct(km, base), "S": S}
    return out


def parameter_sensitivity(mode="recycle", frac=0.10, window=WINDOW):
    """Each kinetic parameter +/- frac.

    Returns base KPIs and {param: {"plus": %change, "minus": %change, "S": normalized}}
    with S = (Y+ - Y-) / (2 * frac * Y0) for every KPI.
    """
    base = run_case(mode, window=window)

    def run(key, value):
        return run_case(mode, par={**PAR, key: value}, window=window)

    return base, _one_at_a_time(PAR, run, frac, base)


def operating_sensitivity(mode="recycle", keys=OP_KEYS, frac=0.10, window=WINDOW):
    """Operating conditions +/- frac (same output format as parameter_sensitivity)."""
    base = run_case(mode, window=window)

    def run(key, value):
        return run_case(mode, op={**OP, key: value}, window=window)

    return base, _one_at_a_time({k: OP[k] for k in keys}, run, frac, base)


def initial_condition_sensitivity(mode="recycle", frac=0.10, dP0=0.01, window=WINDOW):
    """X0, S0, W0, V0 +/- frac; P0 (= 0) + dP0 only.
    V0 is changed together with OP["V0"] (throughput scales with volume)."""
    base = run_case(mode, window=window)
    out = {}
    for i, name in enumerate(IC_NAMES):
        cases = {}
        for sign, label in [(+1, "plus"), (-1, "minus")]:
            if name == "P0" and sign < 0:
                continue
            y0 = Y0.copy()
            op = OP
            if name == "P0":
                y0[i] += dP0
            else:
                y0[i] *= 1 + sign * frac
            if name == "V0":
                op = {**OP, "V0": y0[4]}
            cases[label] = _pct(run_case(mode, op=op, y0=y0, window=window), base)
        out[name] = cases
    return base, out


def efficiency_sweep(key, values, mode="recycle", window=WINDOW):
    """Vary one recycle efficiency ("eta_S" or "eta_W"), the other stays at its OP value.
    Returns rows (value, KPIs, %change vs the OP value)."""
    base = run_case(mode, window=window)
    rows = []
    for v in values:
        k = run_case(mode, op={**OP, key: v}, window=window)
        rows.append((v, k, _pct(k, base)))
    return base, rows


def compare_to_conventional(cases, window=WINDOW):
    """cases: {name: OP overrides for the recycle run}.
    Returns the conventional KPIs and {name: (KPIs, %change vs conventional)}."""
    conv = run_case("perfusion", window=window)
    out = {}
    for name, overrides in cases.items():
        k = run_case("recycle", op={**OP, **overrides}, window=window)
        out[name] = (k, _pct(k, conv))
    return conv, out
