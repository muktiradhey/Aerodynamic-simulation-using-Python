"""
main.py

What this file does:
    Entry point of the thin airfoil theory program. Takes all user inputs,
    calls the analysis functions from the other files, and displays results
    and plots for each airfoil.

How to run:
    python main.py

Inputs (from user at runtime):
    Number of airfoils, airfoil type (NACA or custom), camber parameters,
    angle of attack, chordwise slope point, and optional CFD comparison data.

Outputs:
    Printed values: Fourier coefficients, Cl, Cm, bound circulation,
                    line integral circulation, difference between the two.
    Plots: camber lines, camber slopes, Fourier coefficients vs alpha,
           Cl vs alpha, Cm vs alpha, gamma distribution, velocity vector
           field, and pressure distribution.

Assumptions:
    All function files (camber_line.py, camber_slope.py, etc.) must be in
    the same folder as this file.
    Chord normalised to 1. Free stream velocity V_inf = 1.
"""

import numpy as np
from camber_slope              import camber_slope, custom_camber_slope
from thin_airfoil_coefficients import thin_airfoil_coefficients
from circulation               import gamma_distribution, line_integral_circulation, bound_circulation
from pressure_distribution     import pressure_distribution
from plots                     import (plot_camber_lines, plot_camber_slopes,
                                       plot_fourier_coeffs, plot_cl_cm,
                                       plot_gamma, plot_vector_field, plot_pressure)


def main():

    # collect number of airfoils to analyse
    while True:
        try:
            num_airfoils = int(input("How many airfoils do you want to analyse? "))
            if num_airfoils >= 1:
                break
            print("Strictly follow the bound. Enter at least 1.")
        except ValueError:
            print("Strictly follow the bound. Enter a whole number.")

    airfoils = []   # list of dicts, one per airfoil, storing all its parameters

    # collect parameters for each airfoil
    for i in range(num_airfoils):
        print(f"\nAirfoil {i+1}:")
        print("  [1] NACA 4-digit airfoil (enter m and p)")
        print("  [2] Custom airfoil : enter camber function f(x)")

        # validate airfoil type choice
        while True:
            choice = input("Your choice [1/2]: ").strip()
            if choice in ('1', '2'):
                break
            print("Strictly follow the bound. Enter 1 or 2.")

        if choice == '2':
            print("Enter f(x) using 'x'. Numpy is available as 'np'.")
            print("  e.g.  0.05*np.sin(np.pi*x)   or   0.06*x*(1-x)")

            # validate that the expression is a valid Python expression
            while True:
                expr = input("f(x) = ").strip()
                try:
                    test_fn = eval(f"lambda x: {expr}", {"np": np})
                    test_fn(0.5)   # test it runs without error at a sample point
                    camber_fn = test_fn
                    break
                except Exception:
                    print("Strictly follow the bound. Invalid expression, try again.")

            label = f'f(x) = {expr}'   # label used in all plots and prints
            m, p  = 0.0, 0.0           # m and p unused for custom airfoil but kept for function calls

        else:
            # validate maximum camber m (0 to 9%)
            while True:
                try:
                    m = float(input("Enter maximum camber m (in percentage, e.g. 2 for 2%): ")) / 100
                    if 0.0 <= m <= 0.09:
                        break
                    print("Strictly follow the bound. m must be between 0 and 9 (%).")
                except ValueError:
                    print("Strictly follow the bound. Enter a number.")

            # validate position of maximum camber p (1 to 9 in tenths)
            while True:
                try:
                    p_raw = float(input("Enter position of maximum camber p (in tenths of chord, e.g. 4 for 0.4c): "))
                    if m == 0 or (1 <= p_raw <= 9):
                        p = p_raw / 10   # convert tenths to fraction
                        break
                    print("Strictly follow the bound. p must be between 1 and 9.")
                except ValueError:
                    print("Strictly follow the bound. Enter a number.")

            label     = f'NACA m={m}, p={p}'   # label used in all plots and prints
            camber_fn = None                     # None signals use of analytic NACA slope
            print(f"Maximum Camber = {m},  Position of maximum Camber = {p}")

        # validate angle of attack
        while True:
            try:
                alpha = float(input(f"Enter angle of attack for {label} (in degrees, between -3 and 12): "))
                if -3 <= alpha <= 12:
                    break
                print("Strictly follow the bound. Alpha must be between -3 and 12 degrees.")
            except ValueError:
                print("Strictly follow the bound. Enter a number.")

        # validate chordwise position for slope query
        while True:
            try:
                x_pt = float(input(f"Enter chordwise position to find camber slope for {label} (normalised, between 0 and 1): "))
                if 0.0 <= x_pt <= 1.0:
                    break
                print("Strictly follow the bound. Chordwise position must be between 0 and 1.")
            except ValueError:
                print("Strictly follow the bound. Enter a number.")

        airfoils.append({"label": label, "m": m, "p": p,
                         "camber_fn": camber_fn, "alpha": alpha, "x_pt": x_pt})

    # plot all camber lines together on one figure
    plot_camber_lines(airfoils)

    # plot all camber slopes together on one figure
    plot_camber_slopes(airfoils)

    # print slope at the user-specified chordwise point for each airfoil
    for af in airfoils:
        if af["camber_fn"] is not None:
            s = custom_camber_slope(af["camber_fn"], np.array([af["x_pt"]]))[0]
        else:
            s = camber_slope(np.array([af["x_pt"]]), af["m"], af["p"])[0]
        print(f"{af['label']} : slope at x = {af['x_pt']} is {s:.6f}")

    # alpha range for sweeping Cl, Cm, and Fourier coefficients
    alpha_range = np.linspace(-3, 12, 50)   # 50 points from -3 to 12 degrees
    alpha_cfd   = [-3, 0, 3, 6, 9, 12]     # standard alphas matching CFD runs

    # per-airfoil analysis and plots
    for af in airfoils:
        m         = af["m"]          # max camber fraction
        p         = af["p"]          # max camber position fraction
        camber_fn = af["camber_fn"]  # custom camber callable or None
        label     = af["label"]      # airfoil name string
        alpha     = af["alpha"]      # angle of attack in degrees

        print(f"\n{label}")

        # compute and print Fourier coefficients at the given alpha
        A0, A1, A2, Cl, Cm = thin_airfoil_coefficients(alpha, m, p, camber_fn=camber_fn)
        print(f"Fourier coefficients at alpha = {alpha} deg:")
        print("  A0 =", A0)
        print("  A1 =", A1)
        print("  A2 =", A2)
        print("  Cl =", Cl)
        print("  Cm (about c/4) =", Cm)

        # sweep Fourier coefficients, Cl, Cm over the full alpha range
        A0_list, A1_list, A2_list, Cl_list, Cm_list = [], [], [], [], []
        for a in alpha_range:
            A0_, A1_, A2_, Cl_, Cm_ = thin_airfoil_coefficients(a, m, p, camber_fn=camber_fn)
            A0_list.append(A0_)
            A1_list.append(A1_)
            A2_list.append(A2_)
            Cl_list.append(Cl_)
            Cm_list.append(Cm_)

        # plot Fourier coefficients vs alpha
        plot_fourier_coeffs(alpha_range, A0_list, A1_list, A2_list, label)

        # ask whether to compare with CFD data for this airfoil
        while True:
            cfd_choice = input(f"\nCompare with CFD data for {label}? (y/n): ").strip().lower()
            if cfd_choice in ('y', 'n'):
                break
            print("Strictly follow the bound. Enter y or n.")

        if cfd_choice == 'y':
            # print theory values at CFD alphas for reference
            print(f"Theory values at standard alphas ({label}):")
            print("Alpha    Cl(theory)    Cm(theory)")
            for a in alpha_cfd:
                A0_, A1_, A2_, Cl_, Cm_ = thin_airfoil_coefficients(a, m, p, camber_fn=camber_fn)
                print(f"{a}        {Cl_:.5f}        {Cm_:.5f}")

            # collect CFD Cl values from user
            print(f"Enter CFD Cl values for {label}:")
            Cl_cfd = []
            for a in alpha_cfd:
                while True:
                    try:
                        val = float(input(f"  Cl at alpha = {a} deg: "))
                        Cl_cfd.append(val)
                        break
                    except ValueError:
                        print("Strictly follow the bound. Enter a number.")

            # collect CFD Cm values from user
            print(f"Enter CFD Cm values for {label}:")
            Cm_cfd = []
            for a in alpha_cfd:
                while True:
                    try:
                        val = float(input(f"  Cm at alpha = {a} deg: "))
                        Cm_cfd.append(val)
                        break
                    except ValueError:
                        print("Strictly follow the bound. Enter a number.")

            # plot Cl and Cm vs alpha with CFD overlay
            plot_cl_cm(alpha_range, Cl_list, Cm_list, label,
                       alpha_cfd=alpha_cfd, Cl_cfd=Cl_cfd, Cm_cfd=Cm_cfd)
        else:
            # plot Cl and Cm vs alpha without CFD data
            plot_cl_cm(alpha_range, Cl_list, Cm_list, label)

        # compute and plot gamma distribution vs theta
        theta, gamma, x_pts = gamma_distribution(alpha, m, p, camber_fn=camber_fn)
        plot_gamma(theta, gamma, label, alpha)

        # compute bound circulation by integrating gamma along the chord
        Gamma_bound = bound_circulation(alpha, m, p, camber_fn=camber_fn)
        print(f"Bound Circulation (integral of gamma) = {Gamma_bound:.6f}")

        # compute circulation from velocity line integral around the airfoil
        G_line = line_integral_circulation(alpha, m, p, camber_fn=camber_fn)
        print(f"Circulation (line integral)           = {abs(G_line):.6f}")

        # compute and print difference between the two circulation values
        diff = abs(Gamma_bound - abs(G_line))
        print(f"Difference between the two            = {diff:.6f}")

        # plot velocity vector field
        plot_vector_field(alpha, m, p, label, camber_fn=camber_fn)

        # compute and plot pressure distribution
        x_pts_cp, Cp_upper, Cp_lower = pressure_distribution(alpha, m, p, camber_fn=camber_fn)
        plot_pressure(x_pts_cp, Cp_upper, Cp_lower, label, alpha)


main()
