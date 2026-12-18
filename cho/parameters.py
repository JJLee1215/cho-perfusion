"""
Model inputs: kinetic parameters, operating conditions, initial state.
"""

import numpy as np

# Kinetic parameters
PAR = {
    # Maximum specific growth rates [1/day]
    "mu_max_S": 0.6673,   # on glucose
    "mu_max_W": 0.0100,   # on lactate
    # Maximum specific death rates [1/day]
    "mu_d_max_S": 0.2801, # glucose starvation
    "mu_d_max_W": 0.0508, # lactate toxicity
    # Inhibition constants [g/L]
    "K_I_W": 7.6438,
    "K_I_S": 1.0545,
    # Monod saturation constants [g/L]
    "K_S": 0.3116,
    "K_W": 1.3188,
    # Death constants [g/L]
    "K_d_W": 0.9661,
    "K_d_S": 0.1928,
    # Biomass yields
    "Y_X_S": 1.4858,
    "Y_X_W": 0.6791,
    # Glucose maintenance coefficient
    "m_S": 0.1852,
    # Product yields (Luedeking-Piret)
    "Y_P_XA": 0.0099,     # growth-associated
    "Y_P_XB": 0.0072,     # non-growth-associated
    # Lactate yield from glucose
    "Y_W_S": 1.2224,
}

# Operating conditions
'''
Where VVD comes from: at a cell-specific perfusion rate of 50 pL/cell/day,
holding X_set = 40e9 cells/L in 1 L needs 

                    50e-12 * 40e9 * 1 = 2.0 L/day,

which is VVD * V0. 
The design also assumed a bleed around 0.20 /day; 
the model settles at 0.37 /day instead, because the bleed follows the net
growth rate (see flows.py). 
Neither number is an input to the equations.
'''
OP = {
    "V0": 1.0,               # nominal working volume [L]: sets Q and scales productivity
    "VVD": 2.0,              # total liquid throughput [1/day]  -> Q = VVD * V0
    "X_set": 40.0,           # target VCD [10^9 cells/L], bleed starts here
    "S_feed": 20.0,          # glucose in fresh medium S_f [g/L]
    "eta_S": 1.0,            # glucose recovered in recycle (check_cases.py also tries 0.80)
    "eta_W": 0.0,            # lactate removed in recycle   (check_cases.py also tries 0.90)
    "recycle_fraction": 0.50,  # r: R = r * H
    "F_feed_fb": 0.1,        # fed-batch feed rate [L/day] (V: 1 -> 3 L in 20 days)
}

# Initial state. Order: [X, S, W, P, V, M_harvest, M_fresh]
'''
V starts at the nominal volume, so OP["V0"] is the one place to change it.
Overriding op["V0"] at run time does not reach this array: pass a matching
y0 as well (sensitivity.initial_condition_sensitivity does).
'''
Y0 = np.array([
    10.0,       # X  viable cells [10^9 cells/L]
    4.0,        # S  glucose [g/L]
    0.2,        # W  lactate [g/L]
    0.0,        # P  mAb [g/L]
    OP["V0"],   # V  liquid volume [L]; constant in perfusion, grows in fed-batch
    0.0,        # cumulative harvested mAb [g]
    0.0,        # cumulative fresh medium [L]
])
