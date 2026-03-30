"""
circulation.py

What this file does:
    1. Computes the vortex sheet strength distribution gamma(theta) along
       the camber line using the Glauert Fourier series.
    2. Computes the bound circulation Gamma by integrating gamma over the chord.
    3. Computes circulation independently using a closed velocity line integral
       (Biot-Savart based) around a rectangular contour enclosing the airfoil.
    4. Computes and prints the difference between the two circulation values.

Inputs:
    alpha_deg : angle of attack in degrees
    m         : max camber fraction
    p         : max camber position fraction
    N         : number of points for gamma distribution (default 1000)
    ngrid     : number of grid points per side for line integral (default 50)
    camber_fn : optional callable for custom camber shape

Outputs:
    From gamma_distribution:
        theta : array of Glauert angles (rad), from ~0 to ~pi
        gamma : vortex sheet strength at each theta (non-dimensionalised by V_inf)
        x_pts : corresponding chordwise positions

    From line_integral_circulation:
        scalar value of circulation from the closed contour integral

Assumptions:
    Free stream velocity V_inf = 1 (non-dimensional).
    Chord normalised to 1.
    Rectangular contour: x in [-1, 3], y in [-1.5, 1.5] (4c x 3c domain).
    Kutta condition is automatically satisfied: gamma(theta=pi) = 0.
    theta avoids exact 0 and pi to prevent division by zero in sin(theta).
    Biot-Savart singularity clamped at r^2 = 1e-6.
"""

import numpy as np
from thin_airfoil_coefficients import thin_airfoil_coefficients


def gamma_distribution(alpha_deg, m, p, N=1000, camber_fn=None):
    """
    Returns the vortex sheet strength gamma(theta) along the camber line.

    gamma(theta) = 2 * V_inf * [A0*(1+cos(theta))/sin(theta)
                                + A1*sin(theta) + A2*sin(2*theta)]

    alpha_deg : angle of attack in degrees
    m         : max camber fraction
    p         : max camber position fraction
    N         : number of points
    camber_fn : optional callable for custom camber shape
    """

    # get Fourier coefficients from thin airfoil theory
    A0, A1, A2, _, _ = thin_airfoil_coefficients(alpha_deg, m, p, N, camber_fn)

    theta = np.linspace(0.01, np.pi - 0.01, N)   # Glauert angle, avoid 0 and pi (sin=0 there)
    x_pts = 0.5 * (1.0 - np.cos(theta))           # corresponding chordwise positions

    # Glauert vortex sheet strength formula (V_inf = 1)
    gamma = 2.0 * (A0 * (1.0 + np.cos(theta)) / np.sin(theta)
                   + A1 * np.sin(theta)
                   + A2 * np.sin(2.0 * theta))

    return theta, gamma, x_pts


def _compute_velocity_field(alpha_deg, m, p, X, Y, N_vort=200, camber_fn=None):
    """
    Computes the velocity field (U, V) at grid points (X, Y) using
    free stream plus Biot-Savart induced velocity from the vortex sheet.

    alpha_deg : angle of attack in degrees
    m, p      : NACA camber parameters
    X, Y      : 2D meshgrid arrays of field point coordinates
    N_vort    : number of vortex elements on the camber line
    camber_fn : optional callable for custom camber shape
    """

    alpha_rad = np.radians(alpha_deg)   # angle of attack in radians

    # initialise with free stream components (V_inf = 1)
    U = np.cos(alpha_rad) * np.ones_like(X, dtype=float)   # x-component of velocity
    V = np.sin(alpha_rad) * np.ones_like(Y, dtype=float)   # y-component of velocity

    # get vortex sheet distribution along the camber line
    theta, gamma, x_vort = gamma_distribution(alpha_deg, m, p, N_vort, camber_fn)

    # compute y-coordinates of the vortex points along the camber line
    x_fine = np.linspace(0.0, 1.0, N_vort)   # uniform chordwise positions
    if camber_fn is not None:
        yc_fine = np.array([camber_fn(xi) for xi in x_fine])   # custom camber y-values
    else:
        yc_fine = np.zeros(N_vort)   # default to flat (symmetric)
        if m != 0 and p != 0:
            before = x_fine <= p     # forward region mask
            after  = x_fine > p      # aft region mask
            yc_fine[before] = (m / p**2)    * (2*p*x_fine[before] - x_fine[before]**2)
            yc_fine[after]  = (m / (1-p)**2) * ((1-2*p) + 2*p*x_fine[after] - x_fine[after]**2)

    y_vort = np.interp(x_vort, x_fine, yc_fine)   # camber y at each vortex theta position
    dtheta = np.diff(theta)                         # angular step between vortex elements

    # add Biot-Savart contribution from each vortex element
    for i in range(len(dtheta)):
        x0     = x_vort[i]                                    # vortex element x position
        y0     = y_vort[i]                                    # vortex element y position
        dGamma = gamma[i] * 0.5 * np.sin(theta[i]) * dtheta[i]  # circulation of this element

        dx = X - x0                                           # x-distance from vortex to field point
        dy = Y - y0                                           # y-distance from vortex to field point
        r2 = np.maximum(dx**2 + dy**2, 1e-6)                 # squared distance, clamped to avoid singularity

        # Biot-Savart induced velocity components
        U += +dGamma / (2.0 * np.pi) * dy / r2
        V += -dGamma / (2.0 * np.pi) * dx / r2

    return U, V


def line_integral_circulation(alpha_deg, m, p, ngrid=50, camber_fn=None):
    """
    Computes circulation by integrating velocity around a closed
    rectangular contour (CCW) enclosing the airfoil.

    Gamma = closed_integral (U dx + V dy)

    The rectangle spans x in [-1, 3] and y in [-1.5, 1.5] (4c x 3c).

    alpha_deg : angle of attack in degrees
    m, p      : NACA camber parameters
    ngrid     : number of points along each side of the rectangle
    camber_fn : optional callable for custom camber shape
    """

    xg = np.linspace(-1.0, 3.0, ngrid)    # x grid coordinates
    yg = np.linspace(-1.5, 1.5, ngrid)    # y grid coordinates
    Xg, Yg = np.meshgrid(xg, yg)          # 2D grid of field points

    # compute velocity at all grid points
    Ug, Vg = _compute_velocity_field(alpha_deg, m, p, Xg, Yg, N_vort=140, camber_fn=camber_fn)

    # integrate U along bottom side (y = yg[0], left to right)
    int_bottom = np.trapezoid(Ug[0,  :], xg)

    # integrate V along right side (x = xg[-1], bottom to top)
    int_right  = np.trapezoid(Vg[:,  -1], yg)

    # integrate U along top side (y = yg[-1], right to left, hence negative)
    int_top    = -np.trapezoid(Ug[-1, :], xg)

    # integrate V along left side (x = xg[0], top to bottom, hence negative)
    int_left   = -np.trapezoid(Vg[:,  0], yg)

    return int_bottom + int_right + int_top + int_left


def bound_circulation(alpha_deg, m, p, N=1000, camber_fn=None):
    """
    Computes bound circulation by integrating the vortex sheet strength
    gamma(x) along the chord using the trapezoidal rule.

    Gamma_bound = integral of gamma dx  from 0 to 1

    alpha_deg : angle of attack in degrees
    m, p      : NACA camber parameters
    N         : number of integration points
    camber_fn : optional callable for custom camber shape
    """

    theta, gamma, x_pts = gamma_distribution(alpha_deg, m, p, N, camber_fn)

    Gamma_bound = np.trapezoid(gamma, x_pts)   # integrate gamma over chord positions

    return Gamma_bound
