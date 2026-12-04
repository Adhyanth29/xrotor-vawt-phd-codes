# Actuator_Cylinder.py - 2D actuator cylinder (2DAC) solver for one horizontal slice of a VAWT.
#
# Original author: Carlos Simao Ferreira (TU Delft), building on Bruce LeBlanc's 2DAC Python code;
# used and adapted by Adhyanth Giri Ajay (TU Delft PhD, 2021-2026) for the X-Rotor.
#
# Purpose: implements the 2D actuator cylinder model of Madsen (1982) with the linearised solution
# (Madsen et al. 2014; Cheng et al. 2016) and Madsen's 'modified linear' correction k_a = 1/(1-a).
# The rotor swept circle is replaced by a cylinder carrying normal/tangential volume forces (Q_n, Q_t);
# induced velocities follow from influence integrals of Q_n, and the blade loads follow from blade-element
# theory with tabulated polars. The X-Rotor is solved as a stack of independent slices (one call per slice,
# see VAWT_simulation_engine.model), with a Prandtl-type tip/root loss factor passed in per slice.
# Publication links: (1) WES 2024 (Giri Ajay et al., 'Aerodynamic model comparison for an X-shaped VAWT', Sect. 2.1.2, 2DAC):
# the published WES 2024 2DAC results were produced with this code (confirmed by the author), driven by
# Scritp_calculate_solutions_Primary_Rotor.ipynb + VAWT_simulation_engine.py in this folder. File-name evidence: that notebook
# runs the paper's 2DAC test matrix and writes workbooks named case_XRotor_Uinf_12_tsr_<10*TSR>._pitch_<pitch>.xls, the names
# read by the paper's benchmark_data_storage.m. Geometry and polars of the published runs: XRotor_blade_control_points.xls and
# one polar per blade section from polars/ (aerofoil named in the table, NACA0025 root -> NACA0008 tip, Re = 1.5e7, N_crit = 6).
# (2) XROTOR H2020 deliverable D2.4 (performance and loads of the primary rotor) - evidence: the notebooks here write the
# 'SimulationsOperationalCurve' database folder named in D2.4 and tables/figures matching it. Use for D2.3 is not confirmed.
#
# Non-dimensionalisation inside actuator_cylinder(): rotor radius R = 1, U_inf = 1. Lengths are in units of
# the local slice radius R, velocities in units of U_inf; blade forces per unit span (fn, ft) are therefore in
# units of U_inf^2 * R (multiply by U_inf^2 * R to get N/m when rho is given in kg/m^3), pitching moment mp
# in units of U_inf^2 * R^2.
#
# Coordinate convention (2D slice, as coded): x streamwise (positive downstream), y lateral. The azimuth theta
# is measured from the +y axis: blade/control point at (x, y) = (-R sin(theta), R cos(theta)); theta = 90 deg is
# the most upstream point (x = -R), theta = 270 deg the most downstream point. theta increases with time
# (rotation speed omega > 0), i.e. the blade moves from +y towards -x: at theta = 0 it advances into the wind,
# theta = 0..180 deg is the upwind half and 180..360 deg the downwind half. This agrees with the azimuth used in
# WES 2024 (upwind half theta = 0..180 deg, Sect. 3) and in the XROTOR D2.4 load maps/'azimuth' columns.
# Signs (from the code): vn and the inflow angle phi are positive for flow crossing the cylinder inwards (towards the
# axis), so the normal force fn is positive towards the rotation axis; ft is positive from trailing to leading edge
# (driving). Q_n is the reaction on the flow, positive outwards (Madsen).
# Coned blades (ang_normal): the slice is per unit HEIGHT. The velocity normal to the blade section is the radial
# component times cos(cone); a blade force per unit span F acts over dz/cos(cone) of blade per unit height, so the
# radial loading is F_n cos(cone)/cos(cone) = F_n and the tangential loading (and torque) is F_t/cos(cone) - this is
# consistent with vn*cos(ang_normal), qt/cos(ang_normal) and CP/cos(ang_normal) below (no reference given in the code).
#
# Functions:
#   mod_lin(a, a_lin)                   residual of a - a^2 - a_lin (modified-linear momentum relation; only
#                                       used by commented-out code)
#   def_eval_points(n_el, f, radius)    azimuthal discretisation + influence matrices
#   calculate_influence_matrix(...)     influence coefficients of the linear 2DAC solution
#   dynamic_stall(...)                  Beddoes-Leishman dynamic stall model (optional, ds_flag = 1)
#   actuator_cylinder(...)              main iterative 2DAC solver for one slice -> CT, CP, loads
#   pitch_rate(...)                     helper: pitch rate from a pitch-vs-azimuth schedule (lab-scale radius)
#
# Dependencies: numpy, matplotlib, scipy (fsolve, unused in active code), pandas. Imported as module 'ac' by
# VAWT_simulation_engine.py; must be on the Python path (same folder).
# NOTE: np.trapz is used; it is removed in NumPy >= 2.0 (np.trapezoid) - use an older NumPy to run unchanged.
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import fsolve
import pandas as pd
# plt.style.use('fivethirtyeight')

# Residual of the modified-linear relation a(1-a) = a_lin (a_lin = C_T/4): root gives axial induction a.
# Only referenced by commented-out code in actuator_cylinder().
def mod_lin(a, *data):
    a_lin = data  # a_lin = C_T/4 passed through *data
    y = a - a**2 - a_lin
    return y


# Define the azimuthal control points of the actuator cylinder and their influence matrices.
# Inputs : n_el   number of azimuthal elements [-] (d_theta = 2*pi/n_el)
#          f      radial factor for the evaluation points (f = 1.01: just outside the cylinder, avoids
#                 the singularity of the kernel on the cylinder surface)
#          radius cylinder radius (1 in the non-dimensional solver)
# Outputs: theta  (n_el,) element-centre azimuths [rad], from d_theta/2 to 2*pi - d_theta/2
#          rwx, rwy (n_el, n_el) influence matrices for induced velocities w_x, w_y
def def_eval_points(n_el, f, radius):
    # Define Control Points
    d_theta = 2*np.pi/n_el  # azimuthal element width [rad]
    theta = np.arange(d_theta/2, 2*np.pi, d_theta)
    xc = -radius * np.sin(theta)  # control-point x (streamwise) coordinate
    yc = radius * np.cos(theta)  # control-point y (lateral) coordinate

    xe = f * xc  # evaluation points moved radially by factor f
    ye = f * yc

    rwx, rwy = calculate_influence_matrix(xe, ye, theta, d_theta)
    return theta, rwx, rwy


# Influence coefficients of the linearised 2DAC solution (Madsen 1982 / Madsen et al. 2014):
#   w_x(x,y) = 1/(2 pi) * int Q_n(theta) * [-(x+sin th) sin th + (y-cos th) cos th] / [(x+sin th)^2+(y-cos th)^2] d th
#   w_y(x,y) = 1/(2 pi) * int Q_n(theta) * [-(x+sin th) cos th - (y-cos th) sin th] / [(x+sin th)^2+(y-cos th)^2] d th
# (with the -1 sign applied below). Each element's piecewise-constant Q_n is integrated over its azimuthal
# width theta_d with 1000 trapezoidal sub-points.
# Inputs : xe, ye (n_el,) evaluation points (unit-radius cylinder); theta (n_el,) element centres [rad];
#          theta_d element width [rad].
# Outputs: rwx[i][j], rwy[i][j] = integral over source element i of the kernel evaluated at point j.
# Indexing: w(j) = sum_i Q_n(i) r[i][j], i.e. qn @ r (as used for rwy). For points at f*R the x-kernel depends only
# on cos(theta_j - theta_i) (it tends to the constant -1/2 on the cylinder), so rwx is symmetric and rwx @ qn gives the
# same result; the y-kernel ~ sin(theta_j - theta_i) is antisymmetric, so there the order matters.
def calculate_influence_matrix(xe, ye, theta, theta_d):
    # Calculate the influence matrix
    # returns influence matrices rwx and rwy
    n_el = len(theta)

    rwx = np.zeros([n_el, n_el])
    rwy = np.zeros([n_el, n_el])

    for i in np.arange(n_el):
        # sub-points spanning source element i [rad]
        theta_int = np.linspace(theta[i]-0.5*theta_d, theta[i] + 0.5 * theta_d, 1000)
        for j in np.arange(n_el):
            rx_int = (-1*(xe[j] + np.sin(theta_int)) * np.sin(theta_int) + (ye[j] - np.cos(theta_int)) * np.cos(theta_int)) / ((xe[j] + np.sin(theta_int)) ** 2 + (ye[j] - np.cos(theta_int))**2)
            ry_int = (-1*(xe[j] + np.sin(theta_int)) * np.cos(theta_int) - (ye[j] - np.cos(theta_int)) * np.sin(theta_int)) / ((xe[j] + np.sin(theta_int)) ** 2 + (ye[j] - np.cos(theta_int))**2)

            rwx[i][j] = -1 * np.trapz(rx_int, theta_int)
            rwy[i][j] = -1 * np.trapz(ry_int, theta_int)
    return rwx, rwy

# Beddoes-Leishman dynamic stall model (attached-flow indicial response, leading-/trailing-edge separation
# lags, leading-edge vortex shedding) applied to one revolution of angle of attack.
# Inputs : alpha  (n_el,) angle of attack over one revolution [rad]
#          time   (n_el,) time of each azimuth position [non-dim. time, theta/omega]
#          chord  chord (non-dim. c/R in the solver)
#          u_rel  (n_el,) relative velocity magnitude (non-dim. by U_inf)
#          polar  DataFrame with columns alpha [deg], cl, cd (static polar)
#          constants dict with time constants Tp, Tf, Tv, Tvl (in semi-chords)
# The revolution is repeated n_iter = 10 times so the lagged states become periodic; the last revolution
# is returned.
# Outputs: cl_final, cd_final (n_el,) dynamic lift and drag coefficients [-].
# NOTE: the dynamic-stall branch is only used when ds_flag = 1; it receives alpha without the
# pol_angle_pitch shift used in the static-polar branch of actuator_cylinder().
def dynamic_stall(alpha, time, chord, u_rel, polar, constants):
    # Calculates dynamic stall using the Beddoes-Leishman Approach
    # Inputs
    # offset = 1.38 # degrees offset
    offset = 0  # degrees offset

    # NOTE: 'a' (speed of sound) is overwritten by the polar loop variable below
    a = 343         # Speed of sound [m/s]
    n_iter = 10     # number of iterations
    n_el = len(alpha)  # number of azimuth positions per revolution

    # Define cyclic blade pitching oscillations
    # non-dimensional time step between azimuth positions
    dt = time[1] - time[0]      # Time Step
    # ds: semi-chords travelled per time step, ds = 2 u_rel dt / c (the reduced-time increment)
    ds = u_rel * dt / (chord/2)  # relative distance traveled by airfoil in semi-chords

    #extend to size for iterations
    alpha = np.tile(alpha, [1, n_iter])[0]
    time = np.tile(time, [1, n_iter])[0]
    u_rel = np.tile(u_rel, [1, n_iter])[0]
    ds = np.tile(ds, [1, n_iter])[0]

    # Indicial-response (Wagner-function approximation) coefficients A1, A2, b1, b2
    # constants given directly from Beddoes model
    A1 = 0.3
    A2 = 0.7
    b1 = 0.14
    b2 = 0.53
    # constants from leishman book (principles of helicopter aerodynamics)
    # A1 = 0.918
    # A2 = 0.082
    # b1 = 0.366
    # b2 = 0.102

    # eta: recovery factor for the chordwise force; Ka: constant in the impulsive-load time constant
    # T_I = Ka * c / a_sound
    eta = 0.95      # recovery factor
    Ka = 0.75

    # Set constants from input variable
    Tp = constants['Tp']
    Tf = constants['Tf']
    Tv = constants['Tv']
    Tvl = constants['Tvl']

    # Static polar converted to normal (cn) and chordwise (cc) force coefficients:
    # cn = cl cos(alpha) + cd sin(alpha), cc = cl sin(alpha) - cd cos(alpha)
    # Polar
    alpha_st = np.deg2rad(polar.alpha + offset)
    cl_st = polar.cl
    cd_st = polar.cd
    cn_st = cl_st * np.cos(alpha_st) + cd_st * np.sin(alpha_st)
    cc_st = cl_st * np.sin(alpha_st) - cd_st * np.cos(alpha_st)

    # find linear range of airfoil between -5 and 5 degrees aoa
    a_range = np.where(((alpha_st >= np.deg2rad(-5)) & (alpha_st <= np.deg2rad(5))))  # indices of the -5..5 deg linear range

    # Zero-lift angle alpha_0 [rad], cl/cd/cn at alpha = 0, and lift slope cl_a (cl_a is not used below)
    # calculate zero lift aoa, and lift slope of linear region
    alpha_0 = np.interp(0, cl_st[a_range[0]], alpha_st[a_range[0]])
    cl_0 = np.interp(0, alpha_st[a_range[0]], cl_st[a_range[0]])
    cd_0 = np.interp(0, alpha_st[a_range[0]], cd_st[a_range[0]])
    cl_a = np.max(cl_st / (alpha_st - alpha_0))

    cn_0 = np.interp(0, alpha_st[a_range[0]], cn_st[a_range[0]])

    # cn_a: maximum normal-force slope cn/(alpha - alpha_0) in the linear range [1/rad]
    # Maximal normal force curve slope
    cn_a = np.max(cn_st / (alpha_st[a_range[0]] - alpha_0))

    # Critical normal-force limits for leading-edge vortex shedding: first point where dcn/dalpha <= 0
    # within [-15, 0] deg (negative) and (0, 15] deg (positive), scaled by 0.9; else -1.5.
    # NOTE: the else-branches set the limit to -1.5 as soon as an angle outside the search window is met,
    # after which the 'in locals()' test skips further assignment. For a polar starting at negative angles
    # (e.g. -180 deg) both cn_lim_neg and cn_lim_pos therefore end up as -1.5 (also for the positive limit).
    # NOTE: the loop variable 'a' overwrites the speed of sound a = 343 defined above; the impulsive term
    # below (Ka*chord/a) then uses the last polar angle [rad] instead of 343 m/s.
    # Behaviour left unchanged (comments only); relevant only when ds_flag = 1.
    # CN limit for vortex shedding
    cn_slope = np.gradient(cn_st, alpha_st)

    # flag_neg = 1
    # flag_pos = 1
    for i, a in enumerate(alpha_st):
        if 'cn_lim_neg' in locals():
            pass
        elif (a >= np.deg2rad(-15)) & (a <= 0):
            if cn_slope[i] <= 0:
                cn_lim_neg = 0.9 * cn_st[i]
        else: 
            cn_lim_neg = -1.5
            
        if 'cn_lim_pos' in locals():
            pass
        elif (a > 0) & (a <= np.deg2rad(15)):
            if cn_slope[i] <= 0:
                cn_lim_pos = 0.9 * cn_st[i]       
        else:
            cn_lim_pos = -1.5
    
    # #Finally setting Cn limits
    # if (flag_neg):
    #     cn_lim_neg = -1.5
    # if (flag_pos):
    #     cn_lim_pos = 1.5
    

    # Kirchhoff/Helmholtz effective trailing-edge separation point from the static polar:
    # f = (2*sqrt(cn / (cn_a (alpha - alpha_0))) - 1)^2 ; NaN (e.g. negative argument) set to 1 (attached)
    # theoretical separation location corrected for NANs
    f_st = (2 * np.sqrt(cn_st / (cn_a * (alpha_st - alpha_0))) - 1)**2
    f_st[np.isnan(f_st)] = 1

    # State and output arrays over the n_iter repeated revolutions
    # Initialize all of the variables
    length = time.size
    d_alpha = np.zeros(length)
    x = np.zeros(length)
    y = np.zeros(length)
    alpha_e = np.zeros(length)
    d = np.zeros(length)
    cn_c = np.zeros(length)
    cn_i = np.zeros(length)
    cn_attached = np.zeros(length)
    cc_attached = np.zeros(length)
    dp = np.zeros(length)
    cn_prime = np.zeros(length)
    alpha_p = np.zeros(length)
    f_p = np.zeros(length)
    f_prime = np.zeros(length)
    cn_separated = np.zeros(length)
    cc_separated = np.zeros(length)
    tau_v = np.zeros(length)
    df = np.zeros(length)
    cn_vortex = np.zeros(length)
    kn = np.zeros(length)
    cv = np.zeros(length)
    cn = np.zeros(length)
    cc = np.zeros(length)
    cl = np.zeros(length)
    cd = np.zeros(length)


    # Time-marching of the Beddoes-Leishman states (exponential recursion, see Leishman 'Principles of
    # Helicopter Aerodynamics')
    # Dynamic Model

    for n in range(1, length):
        # NOTE: the increment is defined as alpha[n-1] - alpha[n] (opposite sign of the commented line above)
        # d_alpha[n] = alpha[n] - alpha[n-1]
        d_alpha[n] = alpha[n-1] - alpha[n]
        ##### Module 1 - Attached flow: circulatory terms, impulsive terms due to angle of attack and pitch rate

        # Circulatory (deficiency-function) lag states x, y -> effective angle alpha_e and cn_c = cn_a (alpha_e - alpha_0)
        # circulatory
        x[n] = x[n - 1] * np.exp(-b1 * ds[n]) + A1 * d_alpha[n] * np.exp(-b1 * ds[n] / 2)
        y[n] = y[n - 1] * np.exp(-b2 * ds[n]) + A2 * d_alpha[n] * np.exp(-b2 * ds[n] / 2)
        alpha_e[n] = alpha[n] - x[n] - y[n]
        cn_c[n] = cn_a * (alpha_e[n] - alpha_0)

        # Impulsive (non-circulatory) normal force with deficiency function d, time constant Ka*c/a_sound
        # Impulsive
        d[n] = d[n - 1] * np.exp(-dt / (Ka * chord/a)) + \
               (d_alpha[n] - d_alpha[n - 1]) / dt * np.exp(-dt / (2 * Ka * chord / a))
        cn_i[n] = 3 * chord / u_rel[n] * (d_alpha[n] / dt - d[n])

        # Forces in attached flow
        cn_attached[n] = cn_c[n] + cn_i[n]
        cc_attached[n] = cn_a * (alpha_e[n] - alpha_0)**2

        ##### Module 2 - Separated flow: leading and trailing edge pressure response

        # Leading-edge pressure lag (time constant Tp) -> lagged cn_prime, equivalent angle alpha_p and the
        # corresponding static separation point f_p
        # Leading edge pressure response
        dp[n] = dp[n - 1] * np.exp(-ds[n] / Tp) + (cn_attached[n] - cn_attached[n - 1]) * np.exp(-ds[n] / (2 * Tp))
        cn_prime[n] = cn_attached[n] - dp[n]
        alpha_p[n] = (cn_prime[n] - cn_0) / cn_a
        f_p[n] = np.interp(alpha_p[n], alpha_st, f_st)

        # Boundary-layer (trailing-edge separation) lag (time constant Tf) -> dynamic separation point f_prime
        # Trailing edge pressure response
        df[n] = df[n - 1] * np.exp(-ds[n] / Tf) + (f_p[n] - f_p[n - 1]) * np.exp(-ds[n] / (2 * Tf))
        f_prime[n] = f_p[n] - df[n]

        # Kirchhoff normal and chordwise forces with dynamic separation point f_prime
        # Forces in separated flow
        cn_separated[n] = cn_a * ((1 + np.sqrt(f_prime[n]))/2)**2 * alpha_e[n] + cn_i[n]
        cc_separated[n] = eta * cn_a * (alpha_e[n] - alpha_0)**2 * np.sqrt(f_prime[n])

        ##### Module 3 - Vortex shedding
        # Criteria for dynamic stall vortex shedding

        # Non-dimensional vortex time tau_v (semi-chords travelled since the cn_prime limit was exceeded;
        # 0.45 = vortex convection speed relative to u_rel)
        # Time variable
        if (cn_prime[n] > cn_lim_pos) | (cn_prime[n] < cn_lim_neg):
            tau_v[n] = tau_v[n-1] + dt / (chord/2) * u_rel[n] * 0.45
        else:
            tau_v[n] = 0

        # Vortex lift: difference between attached (linear) and Kirchhoff normal force, cv = cn_c (1 - kn)
        # Vortex normal force coefficient
        kn[n] = (1 + np.sqrt(f_prime[n]))**2 / 4
        cv[n] = cn_c[n] * (1 - kn[n])

        # Vortex normal force accumulates while tau_v < Tvl (vortex over the airfoil) and decays with Tv
        # Accumulated vortex normal force due to leading edge separation
        if ((tau_v[n] < Tvl) & (np.abs(cv[n]) - np.abs(cn[n-1]) > 0)):
            cn_vortex[n] = cn_vortex[n - 1] * np.exp(-ds[n] / Tv) + (cv[n] - cv[n - 1]) * np.exp(-ds[n] / (2 * Tv))
        else:
            cn_vortex[n] = cn_vortex[n - 1] * np.exp(-ds[n] / Tv)

        # Total dynamic coefficients; cl/cd back from cn/cc, cd_0 added as zero-lift drag
        # Module 4 : Final force
        cn[n] = cn_vortex[n] + cn_separated[n]
        cc[n] = cc_separated[n]
        cl[n] = cn[n] * np.cos(alpha[n]) + cc[n] * np.sin(alpha[n])
        cd[n] = cn[n] * np.sin(alpha[n]) - cc[n] * np.cos(alpha[n]) + cd_0
    # Select last iteration
    cl_final = cl[-n_el:]
    cd_final = cd[-n_el:]
    cc_final = cc[-n_el:]
    return cl_final, cd_final #, cc_final    # Return new CL and CD


# Main 2DAC solver for one horizontal slice of a VAWT (Madsen's actuator cylinder, modified linear solution).
# Inputs : blades          number of blades B [-]
#          TSR             local tip-speed ratio of the slice, omega r / U_inf [-]
#          c_r             local chord-to-radius ratio c/r [-]
#          ang_normal      angle between the blade and the vertical (cone angle of the blade element) [rad];
#                          0 for a straight H-Rotor blade
#          polar           DataFrame with columns alpha [deg], cl, cd, cm (case sensitive)
#          pol_angle_pitch (n_el,) blade pitch [deg] per azimuth, ADDED to the inflow angle to obtain the angle of
#                          attack for the polar lookup; this is how blade pitch is applied in VAWT_simulation_engine
#                          (pitch below = 0). With phi > 0 for inward flow, a positive value corresponds to the
#                          leading edge rotated towards the rotation axis (the positive-pitch sense of WES 2024,
#                          Sect. 2.2) - confirmed by the author (not stated in the code itself)
#          pitch           geometric pitch [rad], subtracted from the inflow angle and used to rotate loads
#          n_el            number of azimuthal elements [-]
#          tip_correction  Prandtl tip/root loss factor F of this slice [-]; induced velocities are divided by F
#          rho             air density (1 for non-dimensional loads, 1.225 kg/m^3 for dimensional loads)
#          ds_flag         1 = Beddoes-Leishman dynamic stall, 0 = static polar (default)
# Outputs: ct     thrust coefficient of the slice, T'/(0.5 rho U^2 2r) [-] (NaN if not converged)
#          cp     power coefficient of the slice,  P'/(0.5 rho U^3 2r) [-] (NaN if not converged)
#          theta  (n_el,) azimuth of element centres [deg]
#          alpha  (n_el,) inflow angle phi - pitch - twist [deg]; it does NOT include pol_angle_pitch, so it is the
#                 angle of attack only for unpitched sections (stored by the notebooks as 'InflowAngle_degrees')
#          fn     (n_el,) normal force per unit span (positive towards the axis), units of U_inf^2 r (x rho)  [see header]
#          ft     (n_el,) tangential force per unit span (trailing -> leading edge positive), same units
#          mp     (n_el,) pitching moment per unit span, units of U_inf^2 r^2
def actuator_cylinder(blades, TSR, c_r,ang_normal, polar,pol_angle_pitch, pitch, n_el,tip_correction,rho,ds_flag = 0):
    # This function calculates the performance of a VAWT using the actuator cylinder model proposed by Helge Madsen


    pol_alpha = polar.alpha  #Headers are read from the polar files (Case sensitive)
    pol_cl= polar.cl
    pol_cd = polar.cd
    pol_cm = polar.cm


    # Non-dimensional geometry: radius 1, chord = c/r
    # Radius is normalized
    radius = 1
    # Chord is set to maintain C / R ratio
    c = c_r * radius  # chord in units of the slice radius
    twist = 0                        # Twist Angle

    u_inf = 1.0                         # Incoming wind speed
    # rho                       # Air Density, 1 for reference
    # rho = .01308   # Martian Density :)
    omega = TSR * u_inf / radius        # Rotational Speed counter-clockwise +(rad/s)

    # Solver settings
    f = 1.01                        # Factor for evaluation points (mainly to avoid singularity issues in code)
    # f = .99
    tol = .001                          # Tolerance for while loop
    relax = 0.5                         # Relaxation Parameter
    max_iter = 400                      # Maximum number of iterations

    # Azimuthal discretisation and influence matrices (see def_eval_points)
    ## Define Evaluation Points - where induced velocities will be calculated
    # Discretize
    theta, rwx, rwy = def_eval_points(n_el, f, radius)
    # non-dimensional time of each azimuth position (used by the dynamic stall model)
    time = theta/omega
    # Initialise Induced Velocities
# Induced velocities w_x, w_y at the control points, normalised by U_inf (start from zero induction)

    wx = np.zeros(n_el)
    wy = np.zeros(n_el)


    #Initialising simulation parameters
    iter = 0
    x_diff = np.ones(n_el)  # convergence measures of w_x, w_y
    y_diff = np.ones(n_el)
    
    #Initialise blade properties
    alpha = np.zeros(n_el)
    fn = 0.0  # normal force (initial)
    ft = 0.0  # tangential force (initial)
    ct = 0.0
    ka = 0.0
    
    # Beddoes-Leishman time constants in semi-chords (only used if ds_flag = 1)
    #Dynamic Stall constants (from Beddoes-Leishman model)
    Tp = .8        # peak pressure - cn lag (number from delphine, replace with 0.8)
    Tf = 5         # Boundary layer = peak pressure lag (replace with 5)
    Tv = 5         # vortex decay constant (replace with 5)
    Tvl = 5        # trailing edge position, in semichords (replace with 5), or calculate better
    consts = {'Tp': Tp, 'Tf': Tf, 'Tv': Tv, 'Tvl': Tvl}

    # Fixed-point iteration on the induced velocities until both change by less than tol (or max_iter)
    while(np.any(x_diff > tol) or np.any(y_diff > tol)) and (iter < max_iter):
    # for z in np.arange(2):
        iter +=1
        wx_old = wx
        wy_old = wy

        # Relative velocity seen by the blade: freestream + rotation + induction.
        # Blade at (-r sin th, r cos th) moves with (-omega r cos th, -omega r sin th); relative velocity
        # V_rel = U_inf(1 + w_x) + omega r cos th (x), omega r sin th + U_inf w_y (y).
        # Calculate Velocities
        vx = u_inf + omega * radius * np.cos(theta) + u_inf * wx            # Velocity x direction = freestream + rotational + induced
        vy = omega * radius * np.sin(theta) + u_inf * wy                    # velocity y direction = rotational + induced
        
        vt = vx * np.cos(theta) + vy * np.sin(theta)                        # Tangential, leading to trailing
        # The radial component is projected onto the blade-section normal of a coned blade by cos(ang_normal)
        vn = (vx * np.sin(theta) - vy * np.cos(theta))*np.cos(ang_normal)   # Radial, pointing inward and normal to the surface
        v_rel = np.sqrt(vt**2 + vn**2)  # |V_rel| / U_inf

        # Inflow angle phi = atan2(vn, vt) [rad]; angle of attack alpha = phi - pitch - twist [rad]
        # Calculate angle of attack jan 21 2018: updated pitch to positive add
        # phi = np.arctan(vn/vt)
        phi = np.arctan2(vn,vt)

        alpha = phi - pitch - twist 
        
        # Angle of attack used for the polar lookup [deg]: inflow angle plus the per-azimuth pitch pol_angle_pitch.
        # The projection of cl/cd onto cn/ct below uses alpha without this shift, i.e. (for pitch = 0, as called by the
        # engine) the inflow angle phi: cn and ct are then the radial and tangential force coefficients in the rotor
        # frame, which is the frame needed for Q_n and Q_t (they are not chord-normal/chordwise coefficients).
        # NOTE: the dynamic-stall branch below receives alpha without pol_angle_pitch, so blade pitch is ignored there.
        # correct angle for pitch fro polar
        deg_alpha = alpha * 180 / np.pi + pol_angle_pitch

        # interpolate lift and drag
        
        if ds_flag == 1:
            cl, cd = dynamic_stall(alpha, time, c, v_rel, polar, consts) 
        else:
            cl = np.interp(deg_alpha, pol_alpha, pol_cl)
            cd = np.interp(deg_alpha, pol_alpha, pol_cd)

        cm=np.interp(deg_alpha, pol_alpha, pol_cm)  # pitching-moment coefficient from the static polar


        # Blade-element loads: cn = cl cos(alpha) + cd sin(alpha) (normal), ct = cl sin(alpha) - cd cos(alpha)
        # (tangential). Here ct is a blade tangential-force coefficient; the variable is re-used below for the
        # rotor thrust coefficient.
        # Blade Loading
        cn = cl * np.cos(alpha) + cd * np.sin(alpha)
        ct = cl * np.sin(alpha) - cd * np.cos(alpha)

        fn = 0.5 * rho * v_rel ** 2 * c * cn                    # Normal, pointing outwards /// inwards??
        ft = 0.5 * rho * v_rel ** 2 * c * ct                    # Tangential, trailing to leading
        mp = 0.5 * rho * v_rel ** 2 * c**2 * cm                 # pitching moment



        # Rotor (cylinder) volume-force loading from the blade loads, Madsen's normalisation:
        # Q_n = B F_n / (2 pi r rho U^2) (normal), Q_t = -B F_t / (2 pi r rho U^2) / cos(ang_normal) (tangential, per unit
        # height of a coned blade, see header); the forces are rotated by the geometric pitch.
        # NOTE: the pitch terms differ in sign between qt (ft cos - fn sin) and the power integrand further below
        # (ft cos + fn sin); irrelevant for pitch = 0, which is the only value passed by VAWT_simulation_engine.
        #Transforming loads from blades to the rotor
        qn = blades * (fn * np.cos(pitch) - ft * np.sin(pitch)) / (2 * np.pi * radius * rho * u_inf ** 2)
        qt = -blades * (ft * np.cos(pitch) - fn * np.sin(pitch)) / (2 * np.pi * radius * rho * u_inf ** 2)/np.cos(ang_normal) 




        # Linear solution: induced velocities from the normal loading Q_n (rwx symmetric, rwy antisymmetric; see
        # calculate_influence_matrix). Q_t is neglected in the induction (as in the linear 2DAC solution).
        # Influence of control point (i) on other locations (j)
        wx = 1 / (2 * np.pi) * np.matmul(rwx, qn)  # w_x(j) normalised by U_inf
        wy = 1 / (2 * np.pi) * np.matmul(qn, rwy)  # w_y(j) normalised by U_inf

        # Wake term of the linear solution: evaluation points in the downstream half (theta in (pi, 2 pi)) receive
        # the contribution of the loading at theta and at the mirrored upstream element 2 pi - theta
        # (index n_el-1-j). Branch f > 1 is used (points just outside the cylinder); f < 1 is the alternative
        # for points just inside.
        # Add effect of cylinder

        if f > 1:
            for j in np.arange(int(n_el/2), n_el):
                wx[j] = wx[j] + qn[j] - qn[n_el - 1 - j]
        elif f < 1:
            for j in np.arange(int(n_el/2)):
                wx[j] = wx[j] - qn[j]
            for j in np.arange(int(n_el/2), n_el):
                wx[j] = wx[j] - qn[n_el - 1 - j]

        # Slice thrust coefficient C_T = int_0^{2pi} (Q_n sin th + Q_t cos th) d th  (based on 2r per unit height)
        # Thrust Coefficient
        ct = np.trapz(qn * np.sin(theta) + qt * np.cos(theta), theta)

        # a_lin = ct/4
        # data = a_lin
        # a0 = 0.01
        # a = fsolve(mod_lin, a0, args=data)
        # a = 0.0892*ct**3 + 0.0544*ct**2 + 0.2511*ct - 0.0017
        # Axial induction from 1D momentum, C_T = 4a(1-a) -> a = 0.5 - 0.5 sqrt(1 - C_T) (C_T capped at 1)
        cttemp = np.min([ct,1])
        a = 0.5-0.5*np.sqrt(1-cttemp)

        # Modified linear solution (Madsen et al. 2014): k_a = 1/(1-a) scales the linear induced velocities;
        # the tip/root loss factor F increases the induction as w/F
        # Engineering correction factor for linear solution
        ka = np.abs(1/(1-a))  # k_a correction factor

        wx_new = ka * wx/tip_correction
        wy_new = ka * wy/tip_correction

        # Under-relaxation of the induced velocities (relax = weight of the old iterate)
        # Relaxation
        wx = ((1 - relax) * wx_new + relax * wx_old)
        wy = ((1 - relax) * wy_new + relax * wy_old)

        #
        x_diff = abs(wx-wx_old)
        y_diff = abs(wy-wy_old)
        # End While Loop

    # Slice power coefficient: C_P = 1/(2 pi) int B (F_t cos(pitch) + F_n sin(pitch)) omega r / (0.5 rho 2r U^3)
    # / cos(ang_normal) d theta. If not converged, CP and CT are returned as NaN.
    # Power Coefficient through Trapezoidal numerical integration

    if iter < max_iter: # means it has converged
        temp = blades * ((ft * np.cos(pitch) + fn * np.sin(pitch)) * omega * radius) / (0.5 * rho * 2 * radius * u_inf**3)/np.cos(ang_normal) 
        cp = 1 / (2 * np.pi) * np.trapz(temp, theta)  # slice CP (average over one revolution)
    else:
        print('x_diff y_diff ',x_diff, y_diff)
        print('ct ',ct)
        cp = np.nan
        ct = np.nan

    # Convert outputs to degrees
    alpha = 180/np.pi * alpha
    theta = 180/np.pi * theta

    return ct, cp, theta, alpha, fn, ft, mp


# Pitch rate [deg/s] of a prescribed pitch-vs-azimuth schedule: d(pitch)/dt = d(pitch)/d(theta) * omega.
# Inputs : tsr [-], wind [m/s], theta_deg (n,) azimuth [deg], pitch_deg (n,) pitch [deg].
# NOTE: radius is hard-coded to 1.479/2 m (a lab-scale rotor), not the X-Rotor. Not called by the
# solver itself.
def pitch_rate(tsr, wind, theta_deg, pitch_deg):
    radius = 1.479/2
    tip_speed = tsr * wind  # tip speed [m/s]
    d_theta = tip_speed / radius   # Rad/sec of turbine  omega = d_theta
    pitch = np.deg2rad(pitch_deg)  # pitch [rad]
    theta = np.deg2rad(theta_deg)  # azimuth [rad]
    d_phi_d_theta = np.gradient(pitch, theta)
    p_rate = np.rad2deg(d_phi_d_theta * d_theta)
    return p_rate

