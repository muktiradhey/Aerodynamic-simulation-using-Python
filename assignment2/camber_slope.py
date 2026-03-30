"""
camber_slope.py

What this file does:
    Computes the slope of the camber line (dyc/dx) at any point along
    the chord. Works analytically for NACA 4-digit airfoils and using
    central finite differences for any custom camber function f(x).

Inputs:
    For NACA:   x (chordwise position or array, values in [0,1]),
                m (max camber fraction), p (max camber position fraction)
    For custom: camber_fn (callable), x (chordwise position or array)

Outputs:
    dyc_dx : slope of the camber line at each input x value (array)

Assumptions:
    Chord is normalised to 1.
    For symmetric airfoils (m=0 or p=0), slope is zero everywhere.
    Finite difference step h = 1e-5 is small enough for smooth f(x).
    x values outside [0,1] are clipped to the boundary for finite differences.
"""

import numpy as np


def camber_slope(x, m, p):
    """
    Returns the analytic slope dyc/dx of the NACA 4-digit camber line.

    x : chordwise position(s), scalar or array, values in [0, 1]
    m : maximum camber as a fraction of chord
    p : position of maximum camber as a fraction of chord
    """

    x      = np.asarray(x, dtype=float)  # ensure x is a numpy array
    dyc_dx = np.zeros_like(x)             # initialise slope to zero (covers symmetric case)

    if m != 0 and p != 0:
        # masks to split at max camber position
        before_max_camber = x <= p   # forward region
        after_max_camber  = x > p    # aft region

        # analytic derivative of NACA camber formula in the forward region
        dyc_dx[before_max_camber] = (2*m / p**2) * (p - x[before_max_camber])

        # analytic derivative of NACA camber formula in the aft region
        dyc_dx[after_max_camber]  = (2*m / (1-p)**2) * (p - x[after_max_camber])

    return dyc_dx


def custom_camber_slope(camber_fn, x):
    """
    Returns the numerical slope dyc/dx of a custom camber function using
    central finite differences.

    camber_fn : callable, takes a single float x and returns y
    x         : chordwise position(s), scalar or array, values in [0, 1]
    """

    x    = np.asarray(x, dtype=float)   # ensure x is a numpy array
    h    = 1e-5                          # small step size for finite difference

    # shift x forward and backward by h, clipping to stay within [0, 1]
    x_hi = np.clip(x + h, 0.0, 1.0)
    x_lo = np.clip(x - h, 0.0, 1.0)

    # evaluate camber function at shifted positions
    y_hi = np.array([camber_fn(xi) for xi in x_hi])
    y_lo = np.array([camber_fn(xi) for xi in x_lo])

    # central difference formula: (f(x+h) - f(x-h)) / (2h)
    # denominator is x_hi - x_lo to handle endpoint clipping correctly
    return (y_hi - y_lo) / (x_hi - x_lo)
