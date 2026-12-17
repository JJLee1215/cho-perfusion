"""Structural checks of the kinetic model."""


def max_qW_bracket(par):
    """q_W = mu_XW * [ (Y_W_S / Y_X_S) * (mu_XS / mu_max_S) - 1 / Y_X_W ].

    mu_XS / mu_max_S lies in [0, 1], so the bracket is largest when it equals 1:
        max = Y_W_S / Y_X_S - 1 / Y_X_W
    If max < 0, then q_W <= 0 for every S, W >= 0: the model can never produce
    net lactate, and W can only decrease.
    """
    production = par["Y_W_S"] / par["Y_X_S"]
    uptake = 1.0 / par["Y_X_W"]
    return production, uptake, production - uptake