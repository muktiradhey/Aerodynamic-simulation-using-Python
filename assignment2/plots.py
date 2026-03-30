"""
plots.py

What this file does:
    Contains all plotting functions used in the thin airfoil analysis.
    Each function takes computed data and produces a matplotlib figure.

Functions:
    plot_camber_lines     : plots camber lines for all airfoils on one figure
    plot_camber_slopes    : plots camber slopes for all airfoils on one figure
    plot_fourier_coeffs   : plots A0, A1, A2 vs alpha for one airfoil
    plot_cl_cm            : plots Cl and Cm vs alpha for one airfoil,
                            with optional CFD data overlay
    plot_gamma            : plots circulation distribution gamma(theta)
    plot_vector_field     : plots velocity vector field around the airfoil
    plot_pressure         : plots Cp distribution on upper and lower surface

Inputs:
    Varies per function, described in each function's docstring.

Outputs:
    matplotlib figures displayed on screen.

Assumptions:
    Chord normalised to 1.
    V_inf = 1.
    Velocity field domain: x in [-1, 3], y in [-1.5, 1.5] (4c x 3c).
"""

import numpy as np
import matplotlib.pyplot as plt
from camber_line  import naca4digit_camber_line, custom_camber_line
from camber_slope import camber_slope, custom_camber_slope
from circulation  import _compute_velocity_field


def plot_camber_lines(airfoils):
    """
    Plots the camber line for every airfoil in the list on a single figure.

    airfoils : list of dicts, each with keys: label, m, p, camber_fn
    """

    x_arr = np.linspace(0, 1, 1000)   # chordwise positions for plotting

    plt.figure(figsize=(20, 5))
    for af in airfoils:
        # compute camber line for this airfoil
        if af["camber_fn"] is not None:
            _, yc = custom_camber_line(af["camber_fn"])
        else:
            _, yc = naca4digit_camber_line(af["m"], af["p"])
        plt.plot(x_arr, yc, label=af["label"])

    plt.xlabel("x (Chord)")
    plt.ylabel("Camber y")
    plt.title("Camber Lines")
    plt.legend()
    plt.grid(True)
    plt.ylim(-0.1, 0.1)
    plt.show()


def plot_camber_slopes(airfoils):
    """
    Plots the camber slope dyc/dx for every airfoil on a single figure.

    airfoils : list of dicts, each with keys: label, m, p, camber_fn
    """

    x_arr = np.linspace(0, 1, 1000)   # chordwise positions for plotting

    plt.figure(figsize=(20, 5))
    for af in airfoils:
        # compute slope for this airfoil
        if af["camber_fn"] is not None:
            slope = custom_camber_slope(af["camber_fn"], x_arr)
        else:
            slope = camber_slope(x_arr, af["m"], af["p"])
        plt.plot(x_arr, slope, label=af["label"])

    plt.xlabel("x (chordwise position)")
    plt.ylabel("dyc/dx (slope of camber line)")
    plt.title("Camber Slopes")
    plt.legend()
    plt.grid()
    plt.show()


def plot_fourier_coeffs(alpha_range, A0_list, A1_list, A2_list, label):
    """
    Plots Fourier coefficients A0, A1, A2 vs angle of attack.

    alpha_range : array of alpha values in degrees
    A0_list     : list of A0 values corresponding to alpha_range
    A1_list     : list of A1 values
    A2_list     : list of A2 values
    label       : airfoil name for the plot title
    """

    plt.figure()
    plt.plot(alpha_range, A0_list, label="A0")
    plt.plot(alpha_range, A1_list, label="A1")
    plt.plot(alpha_range, A2_list, label="A2")
    plt.xlabel("Angle of Attack (deg)")
    plt.ylabel("Fourier Coefficients")
    plt.title(f"Fourier Coefficients vs alpha ({label})")
    plt.legend()
    plt.grid()
    plt.show()


def plot_cl_cm(alpha_range, Cl_list, Cm_list, label,
               alpha_cfd=None, Cl_cfd=None, Cm_cfd=None):
    """
    Plots Cl vs alpha and Cm vs alpha for one airfoil.
    If CFD data is provided, it is overlaid on the same charts.

    alpha_range : array of alpha values (degrees) for theory curve
    Cl_list     : list of theory Cl values
    Cm_list     : list of theory Cm values
    label       : airfoil name for plot titles
    alpha_cfd   : list of alpha values for CFD points (optional)
    Cl_cfd      : list of CFD Cl values (optional)
    Cm_cfd      : list of CFD Cm values (optional)
    """

    # Cl vs alpha
    plt.figure()
    plt.plot(alpha_range, Cl_list, label="Thin Airfoil Theory")
    if Cl_cfd is not None:
        plt.plot(alpha_cfd, Cl_cfd, "o--", label="CFD")   # overlay CFD data points
    plt.xlabel("Angle of Attack (deg)")
    plt.ylabel("Cl")
    plt.title(f"Cl vs alpha ({label})")
    plt.legend()
    plt.grid()
    plt.show()

    # Cm vs alpha
    plt.figure()
    plt.plot(alpha_range, Cm_list, label="Thin Airfoil Theory")
    if Cm_cfd is not None:
        plt.plot(alpha_cfd, Cm_cfd, "o--", label="CFD")   # overlay CFD data points
    plt.xlabel("Angle of Attack (deg)")
    plt.ylabel("Cm (about c/4)")
    plt.title(f"Cm vs alpha ({label})")
    plt.legend()
    plt.grid()
    plt.show()


def plot_gamma(theta, gamma, label, alpha):
    """
    Plots the vortex sheet strength gamma vs Glauert angle theta.
    Y-axis is capped at the 95th percentile to prevent the leading edge
    singularity from compressing the rest of the curve.

    theta : array of Glauert angles in radians
    gamma : array of vortex sheet strength values
    label : airfoil name for the plot title
    alpha : angle of attack in degrees (for the title)
    """

    y_cap = np.percentile(gamma, 95) * 1.15   # cap to show main curve clearly

    plt.figure()
    plt.plot(theta, gamma)
    plt.xlabel("theta (rad)")
    plt.ylabel("gamma(theta)")
    plt.title(f"Circulation Distribution ({label}, alpha = {alpha} deg)")
    plt.xlim(0, np.pi)
    plt.ylim(0, y_cap)
    plt.xticks([0, np.pi/4, np.pi/2, 3*np.pi/4, np.pi],
               ['0', 'pi/4', 'pi/2', '3pi/4', 'pi'])
    plt.grid(True)
    plt.show()


def plot_vector_field(alpha_deg, m, p, label, ngrid=36, camber_fn=None):
    """
    Plots the velocity vector field around the airfoil in a 4c x 3c domain.
    Vectors are coloured by local speed magnitude.

    alpha_deg : angle of attack in degrees
    m, p      : NACA camber parameters
    label     : airfoil name for the plot title
    ngrid     : number of grid points per direction (default 36)
    camber_fn : optional callable for custom camber shape
    """

    xr = np.linspace(-1.0, 3.0, ngrid)    # x range: 1c upstream to 3c downstream
    yr = np.linspace(-1.5, 1.5, ngrid)    # y range: 1.5c above and below
    X, Y = np.meshgrid(xr, yr)            # 2D grid of field points

    # compute velocity field at all grid points
    U, V = _compute_velocity_field(alpha_deg, m, p, X, Y, N_vort=180, camber_fn=camber_fn)
    mag  = np.sqrt(U**2 + V**2)           # local speed magnitude for colouring

    # compute camber line for overlay on the plot
    xc = np.linspace(0, 1, 300)
    if camber_fn is not None:
        yc = np.array([camber_fn(xi) for xi in xc])
    else:
        yc = np.zeros(300)
        if m != 0 and p != 0:
            yc[xc <= p] = (m / p**2)    * (2*p*xc[xc <= p] - xc[xc <= p]**2)
            yc[xc >  p] = (m / (1-p)**2) * ((1-2*p) + 2*p*xc[xc > p] - xc[xc > p]**2)

    plt.figure(figsize=(9, 6))
    q = plt.quiver(X, Y, U, V, mag, cmap='jet', scale=20, width=0.004)   # velocity arrows, coloured by speed
    plt.plot(xc, yc, 'k-', lw=2.0, label='Camber line')                  # camber line overlay
    plt.colorbar(q, label='|V| / V_inf')
    plt.xlabel('x/c')
    plt.ylabel('y/c')
    plt.title(f'Velocity Vector Field ({label}, alpha = {alpha_deg} deg)')
    plt.gca().set_aspect('equal')
    plt.grid(True, lw=0.4)
    plt.legend()
    plt.tight_layout()
    plt.show()


def plot_pressure(x_pts, Cp_upper, Cp_lower, label, alpha):
    """
    Plots the pressure coefficient distribution on the upper and lower surfaces.
    Y-axis is inverted following aerodynamic convention (suction is up).

    x_pts    : chordwise positions
    Cp_upper : Cp on the upper surface
    Cp_lower : Cp on the lower surface
    label    : airfoil name for the plot title
    alpha    : angle of attack in degrees
    """

    plt.figure()
    plt.plot(x_pts, Cp_upper, label="Upper surface")
    plt.plot(x_pts, Cp_lower, label="Lower surface")
    plt.gca().invert_yaxis()   # aerodynamic convention: negative Cp (suction) at top
    plt.xlabel("x/c")
    plt.ylabel("Cp")
    plt.title(f"Pressure Distribution ({label}, alpha = {alpha} deg)")
    plt.legend()
    plt.grid(True)
    plt.show()
