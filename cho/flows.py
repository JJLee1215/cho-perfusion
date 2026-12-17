"""
Calculation of flow rate for current stuate
"""

from .kinetics import kinetic_rates

MODES = ("fedbatch", "perfusion", "recycle")


def flow_rates(y, mode, op, par):
    """Return F_fresh, F_out (= Q), B, H, R  [L/day]."""
    X, S, W, P, V = y[:5]

    if mode not in MODES:
        raise ValueError(f"Unknown mode {mode!r}; choose one of {MODES}.")

    if mode == "fedbatch":
        # No outflow: B = H = R = 0, feed only -> volume grows
        F_fresh = op["F_feed_fb"]
        return F_fresh, 0.0, 0.0, 0.0, 0.0

    F_out = op["VVD"] * op["V0"]                   # Q
    mu_X = kinetic_rates(X, S, W, par)[2]

    # Bleed controller: above X_set, remove the net growth (capped at Q)
    B = min(max(mu_X, 0.0) * V, F_out) if X >= op["X_set"] else 0.0
    H = F_out - B                                  # cell-free harvest
    R = op["recycle_fraction"] * H if mode == "recycle" else 0.0
    F_fresh = F_out - R                            # recycle replaces fresh medium

    return F_fresh, F_out, B, H, R