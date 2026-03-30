"""
thin_airfoil_coefficients.py

What this file does:
    Computes the Glauert thin airfoil theory Fourier coefficients A0, A1, A2
    and the resulting lift coefficient Cl and moment coefficient Cm (about c/4)
    for a given airfoil at a given angle of attack.

Inputs:
    alpha     : angle of attack in degrees
    m         : max camber as a fraction of chord (0 for symmetric)
    p         : position of max camber as a fraction (0 for symmetric)
    N         : number of integration points (default 1000)
    camber_fn : optional callable y=f(x); if provided, uses numerical slope
                instead of the analytic NACA slope

Outputs:
    A0 : zeroth Fourier coefficient (captures angle of attack and camber effect)
    A1 : first Fourier coefficient
    A2 : second Fourier coefficient
    Cl : lift coefficient  =  pi * (2*A0 + A1)
    Cm : moment coefficient about c/4  =  -(pi/4) * (A1 - A2)

Assumptions:
    Thin airfoil theory (small angles, small camber).
    Chord normalised to 1.
    Glauert variable substitution: x = (1 - cos(theta)) / 2.
    Integration done numerically using the trapezoidal rule.
"""

import numpy as np
from camber_slope import camber_slope, custom_camber_slope


def thin_airfoil_coefficients(alpha, m, p, N=1000, camber_fn=None):
    """
    Returns A0, A1, A2, Cl, Cm for a given airfoil and angle of attack.

    alpha     : angle of attack in degrees
    m         : max camber fraction
    p         : max camber position fraction
    N         : number of integration points
    camber_fn : optional callable for custom camber shape
    """

    alpha_rad = alpha * (np.pi / 180)          # convert degrees to radians

    theta = np.linspace(0, np.pi, N)           # Glauert angle variable from 0 to pi
    x     = (1 - np.cos(theta)) / 2            # chordwise positions via Glauert substitution

    # get camber slope: analytic for NACA, numerical for custom f(x)
    if camber_fn is not None:
        dyc_dx = custom_camber_slope(camber_fn, x)   # numerical central difference slope
    else:
        dyc_dx = camber_slope(x, m, p)               # analytic NACA slope

    # Fourier coefficients from Glauert thin airfoil theory
    A0 = alpha_rad - (1/np.pi) * np.trapezoid(dyc_dx, theta)             # A0: zeroth coefficient
    A1 = (2/np.pi)  * np.trapezoid(dyc_dx * np.cos(theta),   theta)      # A1: first coefficient
    A2 = (2/np.pi)  * np.trapezoid(dyc_dx * np.cos(2*theta), theta)      # A2: second coefficient

    # lift coefficient from Kutta-Joukowski and Glauert result
    Cl = np.pi * (2*A0 + A1)

    # moment coefficient about c/4 (aerodynamic centre for thin airfoils)
    Cm = abs((-np.pi/4) * (A1 - A2))

    return A0, A1, A2, Cl, Cm
