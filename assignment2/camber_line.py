"""
camber_line.py

What this file does:
    Generates the camber line (y vs x) for a given airfoil.
    Works for both NACA 4-digit airfoils and any custom camber
    function y = f(x) supplied by the user.

Inputs:
    For NACA:   m (max camber as a fraction, e.g. 0.02),
                p (position of max camber as a fraction, e.g. 0.4),
                N (number of points along the chord, default 1000)
    For custom: camber_fn (a Python callable, e.g. lambda x: 0.05*sin(pi*x)),
                N (number of points, default 1000)

Outputs:
    x  : array of chordwise positions from 0 to 1
    yc : array of camber line y-coordinates corresponding to x

Assumptions:
    Chord length is normalised to 1 (leading edge at x=0, trailing edge at x=1).
    For a symmetric airfoil, m=0 or p=0, so yc = 0 everywhere.
    The custom function f(x) must be defined for x in [0, 1].
"""

import numpy as np


def naca4digit_camber_line(m, p, N=1000):
    """
    Returns camber line points for a NACA 4-digit airfoil.

    m : maximum camber as a fraction of chord (e.g. 0.02 for 2%)
    p : chordwise position of max camber as a fraction (e.g. 0.4 for 40%)
    N : number of equally spaced points along chord
    """

    x  = np.linspace(0, 1, N)   # chordwise positions from LE to TE
    yc = np.zeros_like(x)        # camber y-values, initialised to zero

    # masks to split the chord at the max camber position
    before_max_camber = x <= p   # region from LE to max camber point
    after_max_camber  = x > p    # region from max camber point to TE

    if p == 0 or m == 0:
        # symmetric airfoil: camber line is flat (yc stays zero)
        pass
    else:
        # NACA 4-digit camber formula for the forward region
        yc[before_max_camber] = (m / p**2) * (2*p*x[before_max_camber] - x[before_max_camber]**2)

        # NACA 4-digit camber formula for the aft region
        yc[after_max_camber]  = (m / (1-p)**2) * ((1-2*p) + 2*p*x[after_max_camber] - x[after_max_camber]**2)

    return x, yc


def custom_camber_line(camber_fn, N=1000):
    """
    Returns camber line points for any user-defined function y = f(x).

    camber_fn : callable that takes a single float x and returns y
    N         : number of equally spaced points along chord
    """

    x  = np.linspace(0, 1, N)                       # chordwise positions from LE to TE
    yc = np.array([camber_fn(xi) for xi in x])       # evaluate f(x) at each point

    return x, yc
