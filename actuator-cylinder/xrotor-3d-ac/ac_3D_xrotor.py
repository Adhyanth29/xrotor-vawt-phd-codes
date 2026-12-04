# ac_3D_xrotor.py - EXPLORATORY 3D actuator-surface test intended as the basis of a 3D AC model for the X-Rotor.
#
# Despite its name the active code does not yet model the X-Rotor: actuator_cylinder() computes the induced
# velocity of a flat square actuator plate (2R x 2R, normal or tilted with respect to the flow) carrying a uniform
# prescribed load C_T = 8/9, using Carlos Simao Ferreira's regularised 3D point-force kernel (calc_terms) plus the
# streamwise wake jump, and plots the velocity components on the x-z plane y = 0. The coned X-Rotor geometry
# (30 deg upper blades, 0.25 root radius, normalised heights 0.866 / 0.417) appears only in commented code.
# Same exploration as notebook 3d_ac_plane.ipynb; Not linked to a publication (exploratory / internal analysis).
#
# Coordinates: x streamwise (freestream +x), y cross-flow, z vertical; lengths / R (or the reference length of the
# commented geometry), velocities / U_inf, loads / (rho*U_inf^2).
# Functions: points(), calc_terms(), dynamic_stall() (Beddoes-Leishman, variant of the 2D-code routine),
# find_nearest(), actuator_cylinder(). Depends on AC_functions.py (imported, used only in commented plots).
# Run: python ac_3D_xrotor.py (the __main__ block reads a polar file that the test does not use).
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
plt.style.use('ggplot')
import time
import os
import AC_functions as acf
import matplotlib.axes as axes
import math

# Control points of a straight actuator cylinder (theta incl. ~2*pi, z centred on 0); x = -r sin(theta),
# y = r cos(theta); xe, ye, ze = f*(x, y, z) are slightly offset evaluation points. Not called in the active code.
def points(n, f, r, height, dheight):
    #To define the control points (discretising theta and height)
    d_theta = 2*np.pi/n  # azimuthal step [rad]
    theta = np.arange(d_theta/2, 2*np.pi+d_theta/2, d_theta)      #arange = start, stop, step

    x = -r*np.sin(theta)
    y = r*np.cos(theta)

    z = np.arange(-height/2, height/2*(1+0.5*dheight), dheight)  # heights centred on z = 0 [-]

    xe = f*x
    ye = f*y
    ze = f*z
    #This is to avoid singularity issues at the cylinder boundaries

    # #Now to find the influence coefficients/matrices
    # mat_x = np.zeros([n, n, n])
    # mat_y = np.zeros([n, n, n])
    # mat_z = np.zeros([n, n, n])

    # #Extra variables for integration wrt theta
    # mx_1 = np.arange(n)
    # my_1 = np.arange(n)
    # mz_1 = np.arange(n)

    # for i in np.arange(n):
    #     h = np.linspace(z[i] - 0.5*dheight, z[i] + 0.5*dheight, 1000)
    #     for j in np.arange(n):
    #         t = np.linspace(theta[j] - 0.5*d_theta, theta[j] + 0.5*d_theta, 1000)
    #         for k in np.arange(n):
    #             R = np.sqrt((xe[k] + np.sin(t))**2 + (ye[k] - np.cos(t))**2 + (ze[k] - h)**2)

    #             mx = (-(xe[k] + np.sin(t))*np.sin(t) + (ye[k] - np.cos(t))*np.cos(t) + (ze[k] - h))/R**3 # + extra term

    #             my = ((ye[k] - np.cos(t))*np.sin(t)/R**1.5)\
    #             + np.cos(t)*((R**2 - (ye[k] - np.cos(t))**2)*(R - (xe[k] + np.sin(t))) + (R*(ye[k] - (np.cos(t))**2)))/(R**3*(R - (xe[k] + np.sin(t))))\
    #             + (ze[k] - h)*(ye[k] - np.cos(t))*(2*R - (xe[k] + np.sin(t)))/(R**3*(R - (xe[k] + np.sin(t)))) #+ the extra term

    #             mz = np.sin(t)*(ze[k] - h)/R**3 + ((R**2 - (ze[k] - h)**2)*(R - (xe[k] + np.sin(t))) + (ze[k] - h)**2*R)/(R**3*(R - (xe[k] + np.sin(t))))\
    #             + np.cos(t) * (ye[k] - np.cos(t) * (ze[k] - h) * (2*R - (xe[k] + np.sin(t))))/(R**3*(R - (xe[k] + np.sin(t)))) #+ extra term


    #             #### The Z term loads should still be modelled well. In the current equation, they are in the same magnitude and direction as the normal ones, but it cannot be the case.

    #             mx_1[k] = np.trapz(mx, t)
    #             my_1[k] = np.trapz(my, t)
    #             mz_1[k] = np.trapz(mz, t)
    #             #end of loop
    #         #Integrate WRT h
    #         mat_x[i][j] = np.trapz(mx_1, h)
    #         mat_y[i][j] = np.trapz(my_1, h)
    #         mat_z[i][j] = np.trapz(mz_1, h)
    #     #end of loop
    # #end of loop
    return theta, x, y, z, xe, ye, ze


# Regularised 3D point-force kernel (Carlos Simao Ferreira's form, same as AC_functions.actuator_surface_3d).
# Target (xe, ye, ze); force element(s) at (x0, y0, z0); normalised force per unit area (qx, qy, qz) / (rho U_inf^2);
# area element area (1 is passed and the area applied after summation). Returns induced (u, v, w) / U_inf.
#   u = A [ -qx x/(4 pi R^3) + (qy y + qz z) x/(4 pi R^3 (R-x)) + (qy y + qz z)(x/R - 1)/(4 pi R (R-x)^2) ]
#   v = A [ -qx y/(4 pi R^3) - qy/(4 pi R (R-x)) + (qy y + qz z) y/(4 pi R^3 (R-x)) + (qy y + qz z) y/(4 pi R^2 (R-x)^2) ]
#   w = same as v with (y, qy) -> (z, qz)
def calc_terms(xe, ye, ze, x0, y0, z0, qx, qy, qz, area, corenormalization = 10e-15):
    #Now to find the influence coefficients/matrices

    x = xe - x0
    y = ye - y0
    z = ze - z0



    # normalize core for issues of divide-by-zero

    # Shift coordinates away from zero by ~corenormalization to avoid 0/0.
    x = x+2*np.sign(x)*corenormalization+corenormalization
    y = y+2*np.sign(y)*corenormalization+corenormalization
    z = z+2*np.sign(z)*corenormalization+corenormalization

    R = np.sqrt(x**2 + y**2 + z**2) + corenormalization

    #Implementation from Paper - seems to be numerically unstable causing it to be unstable close to the actuator surface
    # mx = -1/(4*np.pi)*(qx*x + qy*y + qz*z)/R**3  #+ qx

    # my = -1/(4*np.pi)*qx*y/R**3 \
    #     + 1/(4*np.pi)*qy*((R**2 - y**2)*(R - x) + y**2*R)/(R**3*(R - x)**2)\
    #     + 1/(4*np.pi)*qz*z*y*(2*R - x)/(R**3*(R - x)**2) #+ qy

    # mz = -1/(4*np.pi)*qx*z/R**3 \
    #     + 1/(4*np.pi)*qz*((R**2 - z**2)*(R - x) + z**2*R)/(R**3*(R - x)**2) \
    #     + 1/(4*np.pi)*qy*z*y*(2*R - x)/(R**3*(R - x)**2) #+ qz


    # #Carlos' implementation - this implementation writes the equations in a different form such that the terms with
    # with the dominant force in that direction does not blow up as easily
    mx = (-qx*x/(4*np.pi*(R)**(3))+(qy*y+qz*z)*x/(4*np.pi*(R)**(3)*(R-x))+(qy*y+qz*z)*(x/R-1)/(4*np.pi*R*(R-x)**2))*area

    my = (-qx*y/(4*np.pi*(R)**(3))-qy/(4*np.pi*R*(R-x))+(qy*y+qz*z)*y/(4*np.pi*R**(3)*(R-x))+(qy*y+qz*z)*y/(4*np.pi*R**2*(R-x)**2))*area

    mz = (-qx*z/(4*np.pi*R**(3))-qz/(4*np.pi*R*(R-x))+(qy*y+qz*z)*z/(4*np.pi*R**(3)*(R-x))+(qy*y+qz*z)*z/(4*np.pi*R**2*(R-x)**2))*area

    return mx, my, mz

# Beddoes-Leishman dynamic-stall model (indicial formulation; module structure as in Leishman's
# 'Principles of Helicopter Aerodynamics'). Variant of the routine of the 2D AC codes (Bruce LeBlanc's code /
# actuator_cylinder_x.py). The three copies in this folder are identical to each other but differ in detail from the
# current actuator_cylinder_x.dynamic_stall (e.g. in the cn_lim search below).
# Inputs:  alpha  angle of attack over one revolution [rad], shape (n_el,)
#          time   time of each azimuth sample (here theta/omega, non-dimensional in the AC) - only dt is used
#          chord  chord (same length unit as u_rel*dt), u_rel relative velocity per sample (shape (n_el,))
#          polar  static polar DataFrame with columns 'alpha' [deg], 'CL', 'CD'
#          constants dict with time constants Tp, Tf, Tv, Tvl [semichords]
# Returns: (cl, cd) dynamic coefficients for the last of n_iter repeated revolutions (periodic state), shape (n_el,).
# Only called by actuator_cylinder_3D.actuator_cylinder when ds_flag == 1 (default 0 = static polars); the prescribed-
# load test drivers of this folder never call it. NOTE: the caller passes alpha WITHOUT the polar_pitch offset, so a
# pitch offset would be ignored for cl, cd with dynamic stall. NOTE: the polar column names used here ('CL','CD')
# differ from those used for static interpolation in actuator_cylinder ('cl','cd').
def dynamic_stall(alpha, time, chord, u_rel, polar, constants):
    # Calculates dynamic stall using the Beddoes-Leishman Approach
    # Inputs
    # offset = 1.38 # degrees offset
    offset = 0  # degrees offset  # zero-lift angle offset [deg] (not used: 0)

    a = 343         # Speed of sound [m/s]  # speed of sound [m/s] (overwritten in the cn_lim loop below, see NOTE)
    n_iter = 10     # number of iterations  # number of repeated revolutions
    n_el = len(alpha)  # samples per revolution

    # Define cyclic blade pitching oscillations
    # Time step and non-dimensional distance travelled per step in semichords: ds = 2*u_rel*dt/c.
    dt = time[1] - time[0]      # Time Step
    ds = u_rel * dt / (chord/2)  # relative distance traveled by airfoil in semi-chords

    # Repeat the revolution n_iter times so that the lag states reach a periodic solution.
    #extend to size for iterations
    alpha = np.tile(alpha, [1, n_iter])[0]
    time = np.tile(time, [1, n_iter])[0]
    u_rel = np.tile(u_rel, [1, n_iter])[0]
    ds = np.tile(ds, [1, n_iter])[0]

    # Circulatory indicial function: two-term exponential approximation with Beddoes' constants (A1 + A2 = 1).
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

    # eta: chordwise-force recovery factor; Ka: factor in the impulsive (non-circulatory) time constant Ka*c/a.
    eta = 0.95      # recovery factor  # recovery factor of the chordwise force
    Ka = 0.75

    # Set constants from input variable
    Tp = constants['Tp']
    Tf = constants['Tf']
    Tv = constants['Tv']
    Tvl = constants['Tvl']

    # Static polar converted to normal (cn) and chordwise (cc) force coefficients.
    # Polar
    alpha_st = np.deg2rad(polar['alpha'] + offset)
    cl_st = polar['CL']
    cd_st = polar['CD']
    cn_st = cl_st * np.cos(alpha_st) + cd_st * np.sin(alpha_st)
    cc_st = cl_st * np.sin(alpha_st) - cd_st * np.cos(alpha_st)

    # find linear range of airfoil between -5 and 5 degrees aoa
    a_range = np.where(((alpha_st >= np.deg2rad(-5)) & (alpha_st <= np.deg2rad(5))))  # indices of the quasi-linear range -5..5 deg

    # Zero-lift angle alpha_0 [rad] and cl, cd, cn at alpha = 0 from the linear range.
    # calculate zero lift aoa, and lift slope of linear region
    alpha_0 = np.interp(0, cl_st[a_range[0]], alpha_st[a_range[0]])
    cl_0 = np.interp(0, alpha_st[a_range[0]], cl_st[a_range[0]])
    cd_0 = np.interp(0, alpha_st[a_range[0]], cd_st[a_range[0]])
    # cl_a (lift-curve slope estimate) is not used below.
    cl_a = np.max(cl_st / (alpha_st - alpha_0))

    cn_0 = np.interp(0, alpha_st[a_range[0]], cn_st[a_range[0]])

    # Maximal normal force curve slope
    cn_a = np.max(cn_st / (alpha_st[a_range[0]] - alpha_0))  # maximum normal-force slope in the linear range [1/rad]

    # CN limit for vortex shedding
    cn_slope = np.gradient(cn_st, alpha_st)  # d(cn)/d(alpha) of the static polar

    # Critical normal-force coefficients for leading-edge separation (positive / negative stall). Intended: 0.9 * cn at
    # the first point where d(cn)/d(alpha) <= 0 within 0..+15 deg (or -15..0 deg), otherwise +-1.5.
    # NOTE: as coded, the 'else' branches belong to the angle-range tests, so the first polar row lying outside the range
    # already sets the limit. For a polar that starts below -15 deg (e.g. a 360-deg polar) both limits are therefore
    # fixed to -1.5 / +1.5 at the first row and the stall search is never performed.
    # NOTE: the loop variable 'a' overwrites the speed of sound a = 343 defined above, so the impulsive time
    # constant Ka*chord/a further down uses the last polar angle [rad] instead of 343 m/s.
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
            cn_lim_pos = 1.5

    # Static trailing-edge separation point from Kirchhoff flow: f = (2*sqrt(cn/(cn_a*(alpha-alpha_0))) - 1)^2;
    # nan (e.g. at alpha = alpha_0) set to 1 (fully attached).
    # theoretical separation location corrected for NANs
    f_st = (2 * np.sqrt(cn_st / (cn_a * (alpha_st - alpha_0))) - 1)**2
    f_st[np.isnan(f_st)] = 1

    # State and output arrays over the n_iter-times extended time series.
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


    # Time marching of the four B-L modules.
    # Dynamic Model

    for n in range(1, length):
        # d_alpha[n] = alpha[n] - alpha[n-1]
        # NOTE: increment defined as alpha[n-1] - alpha[n] (sign opposite to the commented line above); kept as is.
        d_alpha[n] = alpha[n-1] - alpha[n]
        ##### Module 1 - Attached flow: circulatory terms, impulsive terms due to angle of attack and pitch rate

        # Deficiency functions X, Y of the circulatory response -> effective angle alpha_e and circulatory cn_c.
        # circulatory
        x[n] = x[n - 1] * np.exp(-b1 * ds[n]) + A1 * d_alpha[n] * np.exp(-b1 * ds[n] / 2)
        y[n] = y[n - 1] * np.exp(-b2 * ds[n]) + A2 * d_alpha[n] * np.exp(-b2 * ds[n] / 2)
        alpha_e[n] = alpha[n] - x[n] - y[n]  # effective angle of attack [rad]
        cn_c[n] = cn_a * (alpha_e[n] - alpha_0)  # circulatory normal-force coefficient

        # Impulsive (non-circulatory) normal force from the rate of change of alpha: cn_i = 4*Ka*c/V*(d_alpha/dt - D) with
        # 4*Ka = 3; deficiency function D with time constant Ka*c/a (see the NOTE on 'a' above).
        # Impulsive
        d[n] = d[n - 1] * np.exp(-dt / (Ka * chord/a)) + \
               (d_alpha[n] - d_alpha[n - 1]) / dt * np.exp(-dt / (2 * Ka * chord / a))
        cn_i[n] = 3 * chord / u_rel[n] * (d_alpha[n] / dt - d[n])  # impulsive normal-force coefficient

        # Forces in attached flow
        cn_attached[n] = cn_c[n] + cn_i[n]
        cc_attached[n] = cn_a * (alpha_e[n] - alpha_0)**2

        ##### Module 2 - Separated flow: leading and trailing edge pressure response

        # Lagged normal force cn' (pressure lag Tp) and equivalent angle alpha_p -> lagged separation point f_p.
        # Leading edge pressure response
        dp[n] = dp[n - 1] * np.exp(-ds[n] / Tp) + (cn_attached[n] - cn_attached[n - 1]) * np.exp(-ds[n] / (2 * Tp))
        cn_prime[n] = cn_attached[n] - dp[n]  # lagged normal-force coefficient
        alpha_p[n] = (cn_prime[n] - cn_0) / cn_a  # equivalent angle for the lagged cn [rad]
        f_p[n] = np.interp(alpha_p[n], alpha_st, f_st)  # separation point from the static f(alpha) table

        # Boundary-layer lag Tf on the separation point -> f'.
        # Trailing edge pressure response
        df[n] = df[n - 1] * np.exp(-ds[n] / Tf) + (f_p[n] - f_p[n - 1]) * np.exp(-ds[n] / (2 * Tf))
        f_prime[n] = f_p[n] - df[n]  # lagged separation point

        # Kirchhoff normal and chordwise force with the lagged separation point.
        # Forces in separated flow
        cn_separated[n] = cn_a * ((1 + np.sqrt(f_prime[n]))/2)**2 * alpha_e[n] + cn_i[n]  # normal force with trailing-edge separation
        cc_separated[n] = eta * cn_a * (alpha_e[n] - alpha_0)**2 * np.sqrt(f_prime[n])  # chordwise force with trailing-edge separation

        ##### Module 3 - Vortex shedding
        # Criteria for dynamic stall vortex shedding

        # Non-dimensional vortex time tau_v (semichords) since the critical cn was exceeded.
        # Time variable
        if (cn_prime[n] > cn_lim_pos) | (cn_prime[n] < cn_lim_neg):
            tau_v[n] = tau_v[n-1] + dt / (chord/2) * u_rel[n] * 0.45
        else:
            tau_v[n] = 0

        # Vortex lift increment cv = cn_c*(1 - K_n), K_n = (1 + sqrt(f'))^2/4, accumulated while tau_v < Tvl and |cv|
        # exceeds |cn| of the previous step; otherwise the accumulated vortex lift only decays with time constant Tv.
        # Vortex normal force coefficient
        kn[n] = (1 + np.sqrt(f_prime[n]))**2 / 4
        cv[n] = cn_c[n] * (1 - kn[n])

        # Accumulated vortex normal force due to leading edge separation
        if ((tau_v[n] < Tvl) & (np.abs(cv[n]) - np.abs(cn[n-1]) > 0)):
            cn_vortex[n] = cn_vortex[n - 1] * np.exp(-ds[n] / Tv) + (cv[n] - cv[n - 1]) * np.exp(-ds[n] / (2 * Tv))
        else:
            cn_vortex[n] = cn_vortex[n - 1] * np.exp(-ds[n] / Tv)

        # Total coefficients; cl, cd from cn, cc rotated by alpha, cd_0 added to the drag.
        # Module 4 : Final force
        cn[n] = cn_vortex[n] + cn_separated[n]  # total normal-force coefficient
        cc[n] = cc_separated[n]
        cl[n] = cn[n] * np.cos(alpha[n]) + cc[n] * np.sin(alpha[n])  # dynamic lift coefficient
        cd[n] = cn[n] * np.sin(alpha[n]) - cc[n] * np.cos(alpha[n]) + cd_0  # dynamic drag coefficient
    # Keep only the last revolution.
    # Select last iteration
    cl_final = cl[-n_el:]
    cd_final = cd[-n_el:]
    cc_final = cc[-n_el:]
    return cl_final, cd_final #, cc_final    # Return new CL and CD

# Return the element of the sorted array closest to value (used in commented code to find the local cone radius).
def find_nearest(array,value):
    idx = np.searchsorted(array, value, side="left")
    if idx > 0 and (idx == len(array) or math.fabs(value - array[idx-1]) < math.fabs(value - array[idx])):
        return array[idx-1]
    else:
        return array[idx]

#Actuator Cylinder calculation
# TEST DRIVER (despite the file name): induced velocity of a flat, uniformly loaded actuator PLATE (a 3D
# actuator disc of square shape 2R x 2R in the y-z plane at x = 0, optionally tilted by 'angle' about the y axis).
# Used to verify the 3D actuator-surface kernel and the wake 'jump' term before applying them to the coned
# X-Rotor surface (commented cone geometry with 30 deg upper-blade cone below). All arguments are ignored.
# Returns dict data = {xe, ye, ze: target coordinates, wx, wy, wz: induced velocities / U_inf on the x-z plane}.
def actuator_cylinder(b, tsr, c_r, ang_norm, polar, n, polar_pitch = 0, theta_p = 0, tip_correction = 1, rho = 1.225, ds_flag = 0):

    r = 1 #normalised radius
    u_inf = 1
    #chord = r*c_r
    # omega = tsr*u_inf/r
    # vx = 0
    # vy = 0
    # vz = 0
    # vt = 0
    # vn = 0
    # v_rel = 0
    # d_alpha = 0
    # theta_p = 0
    # relax = 0.75
    # Azimuthal / height resolution (only used by the commented cone code).
    n = 144  # azimuthal elements (overrides the argument n)
    n_height = 144  # height elements
    #Azimuthal angle and integrand matrices
    #theta = np.zeros(n)

    # #Loop conditions
    # tol = 1e-3
    # dx = np.ones(n)
    # dy = np.ones(n)
    # max_iter = 1000
    # iter = 0

    #Initiating variables

    # fn = 0.0
    # ft = 0.0
    # ct = 0.0
    # ka = 0.0
    # c_norm = 0.0
    # c_tan = 0.0
    # cl = 0.0
    # cd = 0.0
    # v_rel = 0.0
    # height_top = 1
    # height = 1
    # X-Rotor-like heights (normalised): total 1.284 = upper 0.866 + lower 0.417. These match the full-scale
    # X-Rotor (upper blade 100 m at 30 deg -> 86.6 m high; lower 65.3 m at 50 deg -> ~42 m) divided by 100 m;
    # the commented cone radius r = z*tan(30 deg) + 0.25 likewise uses the 25 m root radius / 100 m. Only used
    # in commented code.
    height = 1.284  # total normalised height (unused)
    height_top = 0.866  # normalised height of the upper blades (unused)
    height_bot = 0.417  # normalised height of the lower blades (unused)
    dheight = height/n_height  # height step [-] (unused)
    f = 1.01         #evaluation factor for point (to avoid singularity issues for at the edge of the AC)

    #obtaining discretized theta, and integrand matriced for the induced velocity
    #theta, x, y, z, xe, ye, ze = points(n, f, r, height, dheight)
    #time = theta/omega
    # Commented: half-cone surface built from the 30 deg upper-blade cone angle (the planned X-Rotor geometry).
    # # # # theta1 = 0
    # # # # theta2 = 1*np.pi
    # # # # d_theta = (theta2-theta1)/n
    # # # # theta = np.arange(theta1, theta2 + d_theta/2, d_theta)
    # # # # # z_bot = np.arange(-height_bot, 0, dheight)#height/2*(1+0.5/n_height), dheight)
    # # # # # z_top = np.arange(0, height_top, dheight)
    # # # # # z = np.concatenate((z_bot, z_top))

    # # # # z = np.arange(0, height*(1+0.5/n_height), dheight)
    # # # # #r = z
    # # # # # r_top = z_top*np.tan(30*np.pi/180)   #Using geometry of the turbine
    # # # # # r_bot = -z_bot*np.tan(50*np.pi/180)  #Using geometry of the turbine
    # # # # # r = np.concatenate((r_bot, r_top)) + 0.25
    # # # # r = z*np.tan(30*np.pi/180) + 0.25
    # # # # #r = r/np.max(r) #normalising to 1
    # # # # r = r.reshape((len(z),1))/max(r)
    #print(r)

    # Active geometry: flat plate x = 0, -1 <= y, z_ref <= 1 (100 x 100 nodes), rotated by 'angle' about y:
    # z = z_ref cos(angle), x = z_ref sin(angle).
    xac = 0  # initial value, overwritten below
    zac_ref, yac = np.meshgrid(np.linspace(-1,1,100), np.linspace(-1,1,100))  # plate node grids (z_ref, y), shape (100, 100) [-]
    angle = 0*np.pi/180  # tilt of the plate about the y axis [rad] (0 = plate normal to the flow)
    zac = zac_ref*np.cos(angle)  # vertical coordinate of the tilted plate [-]
    xac = zac_ref*np.sin(angle)  # streamwise coordinate of the tilted plate [-]


    # Prescribed load: C_T = 8/9 (Betz-optimal value), applied uniformly as qx = -ct*cos(angle) (force on the
    # flow opposing the freestream).
    # NOTE (normalisation): the kernel works with loads / (rho U_inf^2), for which an actuator disc of conventional thrust
    # coefficient C_T = T/(0.5 rho U_inf^2 A) has q = C_T/2 (as in 3D_actuator_surface_test.ipynb; the cylinder notebooks
    # use C_T/4 on each of the two half surfaces). With q = ct, as here and in 3d_ac_plane.ipynb, 'ct' acts as
    # Delta p/(rho U_inf^2), i.e. a conventional C_T of 2*ct = 16/9: for a large plate the upstream induction tends to
    # -ct/2 and the wake jump is -ct. This load (and the tilted-plate load qx = -ct*cos(angle)) is as intended (author-confirmed).
    #Prescribed loading of CT and the rest will be performed
    #Thrust coeff
    ct = 8/9  # prescribed thrust coefficient [-]
    #a = 0.0892*ct**3 + 0.0544*ct**2 + 0.2511*ct - 0.0017   #uses both Ct=4a(1-a) as well as the glauert correction for a>0.5
                                                            # was implemented in the HAWC2 code
    #ka = np.abs(1/(1-a))

    # #To find induced velocities on the overall flowfield(wx would be updated with effect of cylinder regions)
    # thetaac, zac = np.meshgrid(theta, z)
    # print(r.shape, thetaac.shape)
    # xac = -(r)*np.sin(thetaac)
    # yac = (r)*np.cos(thetaac)
    # print(xac.shape, yac.shape)

    # Body Forces to be used for the integration scheme in AC model
    # # # qx = xac/1*ct*0.5/2
    # # # qy = yac/1*ct*0.5/2
    # # # qz = zac*ct*0
    
    qx = -ct*np.cos(angle)  # normalised streamwise force per unit area (force on the flow) [-]
    qy = 0  # no cross-flow load
    qz = 0  # no vertical load

    #anglet = np.arange(0, 1*theta2, d_theta)

    # U = np.ones([50, 50, len(z) + 10])
    # V = np.zeros([50, 50, len(z) + 10])
    # W = np.zeros([50, 50, len(z) + 10])

    # Target-point coordinate ranges (normalised): thin x band around the plate, |y|, |z| <= 1.5.
    X = np.linspace(-0.15, 0.15, 40)  # streamwise targets [-]
    Y = np.linspace(-1.5, 1.5, 40)  # cross-flow targets [-] (unused in the active code)
    Z = np.linspace(-1.5, 1.5, 40)  # vertical targets [-]

    #anglet = 90*np.pi/180
    #xe = -f*r*np.sin(anglet)
    #ye = f*r*np.cos(anglet)
    #ze = f*z #evaluation point in z


    time1 = time.time()  # wall-clock timer
    # Commented: induction on a coned surface along azimuth and height (upwind half and mirrored downwind half
    # with xac and qy inverted), and a z-plane field with linear-theory jump terms -ct/4 / -ct/2.
    # # # for a in np.arange(0, len(anglet)):  #iterates along azimuth
    # # #     xe = -f*r*np.sin(anglet[a])
    # # #     ye = f*r*np.cos(anglet[a])

    # # #     for i in np.arange(0, len(z)):  #iterates along height

    # # #         wx_temp, wy_temp, wz_temp = calc_terms(xe[i], ye[i], ze[i], xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables for upwind half of rotor
    # # #         wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe[i], ye[i], ze[i], -xac, yac, zac, qx, -qy, qz, 1)  # calculates temp variables for downwind half of rotor (xac and qy are inverted for this reason)

    # # #         wx[a][i] = np.sum(wx_temp+wx_temp2)*dheight*d_theta*r[i]
    # # #         wy[a][i] = np.sum(wy_temp+wy_temp2)*dheight*d_theta*r[i]
    # # #         wz[a][i] = np.sum(wz_temp+wz_temp2)*dheight*d_theta*r[i]

    # # # # wx = np.trapz(np.trapz(wx_temp, r*thetaac), zac[:,0])
    # # # # wy = np.trapz(np.trapz(wy_temp, r*thetaac), zac[:,0])
    # # # # wz = np.trapz(np.trapz(wz_temp, r*thetaac), zac[:,0])




    # # # # # Flowfield over one-plane in Z
    # # # # xe = X*f
    # # # # ye = Y*f
    # # # # ze = -1

    # # # # wx = np.zeros([len(xe), len(ye)])
    # # # # wy = np.zeros([len(xe), len(ye)])
    # # # # wz = np.zeros([len(xe), len(ye)])

    # # # # for i in np.arange(0, len(xe)):
    # # # #     for j in np.arange(0, len(ye)):
    # # # #         wx_temp, wy_temp, wz_temp = calc_terms(xe[i], ye[j], ze, xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables to be integrated for surface section
    # # # #         wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe[i], ye[j], ze, -xac, yac, zac, qx, -qy, qz, 1)

    # # # #         re = find_nearest(z, ze)*np.tan(30*np.pi/180) + 0.25

    # # # #         wx[i][j] = np.sum(wx_temp+wx_temp2)*dheight*d_theta*re
    # # # #         wy[i][j] = np.sum(wy_temp+wy_temp2)*dheight*d_theta*re
    # # # #         wz[i][j] = np.sum(wz_temp+wz_temp2)*dheight*d_theta*re

    # # # #         R = np.sqrt(xe[i]**2 + ye[j]**2)

    # # # #         #Pressure jumps over the actuation surface
    # # # #         if  R < re:
    # # # #             wx[i][j] = wx[i][j] - ct/4   ### this seems to show some strange velocity outside the cylinder
    # # # #         if R > re and xe[i] > 0 and abs(ye[j]) < re:
    # # # #             wx[i][j] = wx[i][j] - ct/2

    # # # # acf.contour_plot(X, Y, 1+np.transpose(wx), re, title=r'Velocity Field for coned rotor',bar_label=r'$V_x/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')

    # # # # acf.contour_plot(X, Y, np.transpose(wy), re, title=r'Velocity Field for coned rotor',bar_label=r'$V_y/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')

    # # # # acf.contour_plot(X, Y, np.transpose(wz), re, title=r'Velocity Field for coned rotor',bar_label=r'$V_z/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')
    # # # # plt.show()



    # Active: induced velocity on the x-z plane y = 0.
    # Flowfield over one-plane in Y
    xe = X*f  # targets slightly scaled by f
    ye = 0  # plane y = 0
    ze = Z*f

    wx = np.zeros([len(xe), len(ze)])  # induced streamwise velocity / U_inf, shape (len(X), len(Z))
    wy = np.zeros([len(xe), len(ze)])  # induced cross-flow velocity / U_inf
    wz = np.zeros([len(xe), len(ze)])  # induced vertical velocity / U_inf

    # Sum of the kernel over all plate elements times the element area (2/100)^2 approximates the surface integral.
    # NOTE: np.linspace(-1, 1, 100) has spacing 2/99, so the element area is slightly underestimated (~2 %).
    for i in np.arange(0, len(xe)):
        for j in np.arange(0, len(ze)):
            wx_temp, wy_temp, wz_temp = calc_terms(xe[i], ye, ze[j], xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables to be integrated for surface section
            #wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe[i], ye, ze[j], -xac, yac, zac, qx, -qy, qz, 1)

            #re = find_nearest(z, ze[j])*np.tan(30*np.pi/180) + 0.25

            wx[i][j] = np.sum(wx_temp)*2/100*2/100
            wy[i][j] = np.sum(wy_temp)*2/100*2/100
            wz[i][j] = np.sum(wz_temp)*2/100*2/100


            #R = np.sqrt(xe[i]**2 + ye**2 + ze[j]**2)

            # Non-potential wake term of the linearised solution: behind the loaded plate (|z| < cos(angle) and downstream
            # of the tilted plate, x > z tan(angle)) the streamwise velocity jumps by -ct (= qx/cos(angle): in the
            # linearised solution the jump behind a loaded surface is q_x/|n_x|, n_x = streamwise component of its unit normal).
            #Pressure jumps over the actuation surface
            if  np.abs(ze[j]) < np.abs(np.cos(angle)) and xe[i] > ze[j]*np.tan(angle):
                wx[i][j] = wx[i][j] - ct
            
            # if R > re and xe[i] > 0 and abs(ye) < re and ze[j] >=0 and ze[j] <= 1:
            #     wx[i][j] = wx[i][j] - ct/2

    # acf.contour_plot(X, Z, 1+np.transpose(wx), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_x/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')

    # acf.contour_plot(X, Z, np.transpose(wy), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_y/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')

    # acf.contour_plot(X, Z, np.transpose(wz), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_z/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')
    # plt.show()
    # plt.contour(X, Z, 1+np.transpose(wx), linewidths = 0)
    # Plots on the x-z plane: wz, wy and the total streamwise velocity 1 + wx (all / U_inf).
    fig, ax = plt.subplots()
    plt.contour(X, Z, np.transpose(wz), linewidths = 0)
    cs = plt.pcolormesh(X, Z, np.transpose(wz), cmap = 'RdBu', vmin = -0.5, vmax = 0.5)
    fig.colorbar(cs, orientation='horizontal')
    
    fig, ax = plt.subplots()
    plt.contour(X, Z, np.transpose(wy), linewidths = 0)
    cs = plt.pcolormesh(X, Z, np.transpose(wy), cmap = 'tab20b', vmin = -0.1, vmax = 0.1)
    fig.colorbar(cs, orientation='horizontal')
    
    fig, ax = plt.subplots()
    plt.contour(X, Z, 1+np.transpose(wx), linewidths = 0)
    cs = plt.pcolormesh(X, Z, 1+np.transpose(wx), cmap = 'tab20b', vmin = 0, vmax = 1)
    fig.colorbar(cs, orientation='horizontal')
    # axes.axline((-r[0], 0), (-r[-1], z[-1]))
    # axes.axline((r[0], 0), (r[-1], z[-1]))
    plt.show()




    time2 = time.time()

    print(time2-time1)  # elapsed time [s]


    # Commented: remaining AC iteration steps (not used in this test).
    # wx = ka*wx/tip_correction
    # wy = ka*wy/tip_correction
    # wz = ka*wz/tip_correction

    #Relaxation factor
    # wx = ((1 - relax) * wx + relax * wx_o)
    # wy = ((1 - relax) * wy + relax * wy_o)
    # wz = ((1 - relax) * wz + relax * wz_o)

    # dx = abs(wx - wx_o)
    # dy = abs(wy - wy_o)
    # dz = abs(wz - wz_o)
    # wx_o = wx
    # wy_o = wy
    # wz_o = wz
    # iter += 1
    # #print(iter)
    # #End While
    # wt = wx*np.cos(theta) + wy*np.sin(theta)     #Tangential induced velocity
    # wn = wx*np.sin(theta) - wy*np.cos(theta)

    # if iter < max_iter: # means it has converged
    #     temp = b * ((ft * np.cos(theta_p) + fn * np.sin(theta_p)) * omega * r) / (0.5 * rho * 2 * r * u_inf**3)
    #     cp = 1 / (2 * np.pi) * np.trapz(temp, theta)

    #     a = a[0][0]
    #     cp = cp[0][0]
    #     ct = ct[0][0]
    #     cl = cl[:][0][0]
    #     cd = cd[:][0][0]
    #     cm = cm[:][0][0]
    #     d_alpha = d_alpha[:][0][0]
    #     fn = fn[:][0][0]
    #     ft = ft[:][0][0]
    #     mp = mp[:][0][0]
    #     print('ct ',ct)
    #     print('cp', cp)
    # else:
    #     print('dx', max(dx))
    #     print('dy', max(dy))
    #     print('dz', max(dz))
    #     print('ct ',ct)
    #     cp = np.nan
    #     ct = np.nan
    # End if

    # Empty figure (left-over).
    #Normal induced velocity
    fig, ax = plt.subplots()
    ax.plot()

    data = {'xe': xe, 'ye': ye, 'ze': ze, 'wx': wx, 'wy': wy, 'wz': wz}

    return data

# Stand-alone run: lab-scale X-Rotor-like data (same values as the WES 2025 rotor: 2 blades, lambda = 4, c = 0.075 m, D = 1.5 m,
# U_inf = 4 m/s); the inputs are ignored by the test driver. NOTE: needs 'polars/NACA0021_Re1p5e7n6.xls'
# relative to the working directory (not in the repository).
if __name__ == '__main__':
    blades = 2  # number of blades
    tsr = 4  # tip-speed ratio [-]
    chord = .075  # chord [m]
    diameter = 1.5  # rotor diameter [m]
    height = 1.5  # rotor height [m]
    radius = diameter/2
    c_r = chord / radius  # chord/radius [-]
    # c_r = 0.14
    n_elements = 36
    # theta_1 = np.linspace(0,2*np.pi,n_elements)
    # pitch = np.deg2rad(10) * np.sin(theta_1 + np.pi/2)
    pitch = np.deg2rad(0)
    # Read in a polar
    cd = os.getcwd()

    u_inf = 4  # freestream velocity [m/s] (unused)

    DSFlag = 0            # Dynamic Stall Flag
    a = 0
    b = 0
    # polarname = 'NACA_0021_T1_Re0.100_M0.00_N9.0_360_M.dat'
    filename = 'polars/' + 'NACA0021_Re1p5e7n6.xls'
    #polars = pd.read_csv(filename)
    polar = (pd.read_excel(filename))
    #b, tsr, c_r, ang_norm, polar, n, polar_pitch = 0, theta_p = 0, tip_correction = 1, rho = 1.225, ds_flag = 0)
    a = actuator_cylinder(blades, tsr, c_r, 0, polar, n_elements)  # returns the data dict of the plate test
    # print('CT: {:.2f}'.format(data['ct']))
    # # data['fn'] = data['fn'].copy() * radius
    # # data['ft'] = data['ft'].copy() * radius

    # plt.figure()
    # plt.plot(data['theta'], data['alpha'])
    # plt.title('Angle of Attack for TSR: {} '.format(tsr))
    # plt.xlabel('Azimuth (deg)')
    # plt.ylabel('Alpha (deg)')

    # plt.figure()
    # plt.plot(data['theta'], data['c_norm'], label='Cn')
    # plt.plot(data['theta'], data['c_tan'], label='Ctan')
    # plt.title('Blade loading for TSR: ' + str(tsr))
    # plt.xlabel('Azimuth (deg)')
    # plt.ylabel('Cn and Ct')
    # plt.legend()

    # # plt.figure()
    # # plt.plot(data['theta'], data['fn'], label='Fn')
    # # plt.plot(data['theta'], data['ft'], label='Ft')
    # # plt.title('Blade loading for TSR: ' + str(tsr))
    # # plt.xlabel('Azimuth (deg)')
    # # plt.ylabel('Fn and Ft [N/m]')
    # # plt.legend()

    # # fig, ax = plt.subplots()
    # # ax.plot(data['alpha'], data['cl'], label='cl')
    # # ax.scatter(data['alpha'], data['cd'], label='cd')
    # # ax.set_title('Lift and Drag Coefficients')
    # # plt.legend()

    # fig, ax = plt.subplots()
    # ax.plot(data['theta'], data['v_rel'])
    # ax.set_xlabel('Theta')
    # ax.set_ylabel('Relative Velocity [m/s]')

    # plt.figure()
    # plt.plot(data['theta'], data['wt'], label='Tangential induced velocities')
    # plt.plot(data['theta'], data['wn'], label='Normal induced velocities')
    # plt.title('Induced Velocities for TSR: ' + str(tsr))
    # plt.xlabel('Azimuth (deg)')
    # plt.ylabel('Wt and Wn')
    # plt.legend

    # plt.show()