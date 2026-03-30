README - Thin Airfoil Theory Program
AE 244 Assignment 2


#WHAT THIS PROGRAM DOES
This program applies thin airfoil theory to analyse one or more airfoils.
It takes camber line information from you and gives you Fourier coefficients,
Cl, Cm, circulation, velocity field, and pressure distribution as plots and
printed numbers.


#FILES IN THIS PROGRAM
All these files must be kept in the same folder. Run only main.py.

    main.py                      : run this file to start the program
    camber_line.py               : generates camber line points
    camber_slope.py              : computes slope of the camber line
    thin_airfoil_coefficients.py : computes A0, A1, A2, Cl, Cm
    circulation.py               : computes gamma distribution, bound
                                   circulation, and line integral circulation
    pressure_distribution.py     : computes Cp on upper and lower surface
    plots.py                     : all plotting functions


#REQUIREMENTS
You need Python 3 installed with these two libraries:
    numpy
    matplotlib

If you do not have them, open terminal and run:
    pip install numpy matplotlib


#HOW TO RUN
1. Keep all the files listed above in the same folder
2. Open terminal and go to that folder
3. Run this command:

    python main.py

The program will ask you everything it needs step by step.


#WHAT THE PROGRAM ASKS AND WHAT YOU MUST ENTER
1. How many airfoils do you want to analyse?
   Enter a whole number, at least 1.
   If you enter 0, a letter, or anything else, the program will say:
   "Strictly follow the bound" and ask again.

2. Airfoil type [1/2]
   Enter exactly 1 or 2, nothing else.
   1 = NACA 4-digit airfoil
   2 = Custom airfoil with your own camber function

   If you enter anything other than 1 or 2, the program will say:
   "Strictly follow the bound" and ask again.

3. If you chose 1 (NACA airfoil):

   Maximum camber m in percentage
   Enter a number between 0 and 9.
   Examples: 2 means 2% camber (like NACA 2412), 0 means symmetric (like NACA 0012)
   Bound: 0 to 9
   If you enter a value outside this, the program says "Strictly follow the bound".

   Position of maximum camber p in tenths of chord
   Enter a number between 1 and 9.
   Examples: 4 means 40% chord (like NACA 2412), 5 means 50% chord
   If m = 0 (symmetric airfoil), p does not matter, enter any value.
   Bound: 1 to 9
   If you enter a value outside this, the program says "Strictly follow the bound".

4. If you chose 2 (Custom airfoil):

   Enter the camber function as a Python expression using x as the variable.
   Numpy is available as np.
   Examples:
       0.05*np.sin(np.pi*x)
       0.06*x*(1-x)
       0.04*(1-x)*x**2
   If your expression has a syntax error or crashes, the program says
   "Strictly follow the bound" and asks you to enter it again.

5. Angle of attack in degrees
   Enter a number between -3 and 12.
   Bound: -3 to 12
   If you enter a value outside this, the program says "Strictly follow the bound".

6. Chordwise position to find camber slope
   Enter a number between 0 and 1.
   0 = leading edge, 1 = trailing edge.
   Bound: 0 to 1
   If you enter a value outside this, the program says "Strictly follow the bound".

7. Compare with CFD data? (y/n)
   After the Fourier coefficient plot, the program asks this for each airfoil.
   Enter exactly y or n.
   If you enter anything else, the program says "Strictly follow the bound".

   If you enter y:
   The program will ask for Cl and Cm values from your CFD simulation
   at alpha = -3, 0, 3, 6, 9, and 12 degrees.
   Enter a number for each one. If you type a letter, it will ask again.


#WHAT YOU GET
After all inputs are collected, for each airfoil the program shows:

    Printed values:
        Fourier coefficients A0, A1, A2
        Cl and Cm at your chosen angle of attack
        Bound circulation (from integrating gamma along chord)
        Circulation from velocity line integral
        Difference between the two circulation values

    Plots (one by one, close each to continue):
       	Camber lines of all airfoils on one plot
        Camber slopes of all airfoils on one plot
        Fourier coefficients vs alpha
        Cl vs alpha (with CFD data if you provided it)
        Cm vs alpha (with CFD data if you provided it)
        Circulation distribution gamma vs theta
        Velocity vector field (4c x 3c domain)
        Pressure coefficient distribution (upper and lower surface)


#NOTES
A new plot will open only after closing the previous plot.
Type the inputs in the terminal itself.
Chord is normalised to 1 in all calculations and plots.
For a symmetric airfoil like NACA 0012, enter m = 0 and p = 0 (or any p).
The Cm is calculated about c/4 (the aerodynamic centre).
The pressure distribution Cp plot has the y-axis flipped as is standard
in aerodynamics (suction appears at the top).
The velocity vector field computation can take a few seconds to run.