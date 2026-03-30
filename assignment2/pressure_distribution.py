"""
pressure_distribution.py

What this file does:
    Computes the pressure coefficient (Cp) distribution on the upper and
    lower surfaces of the airfoil using linearised thin airfoil theory.

Inputs:
    alpha_deg : angle of attack in degrees
    m         : max camber fraction
    p         : max camber position fraction
    N         : number of points along chord (default 1000)
    camber_fn : optional callable for custom camber shape

Outputs:
    x_pts    : chordwise positions corresponding to each Cp value (array)
    Cp_upper : pressure coefficient on the upper surface (array)
    Cp_lower : pressure coefficient on the lower surface (array)

Assumptions:
    Linearised thin airfoil pressure relation: Cp = -/+ gamma(theta) / V_inf.
    V_inf = 1 (non-dimensional).
    Upper surface has suction (lower Cp), lower surface has higher pressure.
    Cp axis is typically plotted inverted by convention.
"""

import numpy as np
from circulation import gamma_distribution


def pressure_distribution(alpha_deg, m, p, N=1000, camber_fn=None):
    """
    Returns chordwise Cp distribution on upper and lower surfaces.

    alpha_deg : angle of attack in degrees
    m         : max camber fraction
    p         : max camber position fraction
    N         : number of points
    camber_fn : optional callable for custom camber shape
    """

    # get vortex sheet strength distribution
    theta, gamma, x_pts = gamma_distribution(alpha_deg, m, p, N, camber_fn)

    Cp_upper = -gamma   # upper surface: suction, Cp is negative (V_inf = 1)
    Cp_lower = +gamma   # lower surface: pressure, Cp is positive

    return x_pts, Cp_upper, Cp_lower
