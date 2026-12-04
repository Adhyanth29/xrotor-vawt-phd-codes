# actuator_cylinder_3D.py - first attempt at a 3D actuator-cylinder (AC) model for the coned X-Rotor (EXPLORATORY).
#
# Extends the author's 2D AC slice model (Actuator Cylinder - XROTOR - Adhyanth/actuator_cylinder_x.py, Madsen's
# modified linear solution; possibly the model behind the 2DAC results of Giri Ajay et al., WES 9, 453-470, 2024 - not
# confirmed which code version produced them) by
#   * a vertical velocity component vz in the blade-normal velocity of coned elements,
#   * a vertical volume force qz = qn*sin(cone angle),
#   * a 3D point-force kernel (calc_terms) integrated over the cylinder surface instead of the 2D influence matrices.
# This is work in progress: the 3D influence integration is not complete (see NOTEs in actuator_cylinder) and the
# 2D 'jump' terms of the linear solution are not yet included. Not linked to a publication (exploratory / internal
# analysis); published 2DAC results do not come from this file. Later work: actuator_cylinder_3D_pres_load.py,
# ac_3D_xrotor.py and the 3d_ac_*.ipynb notebooks (based on Carlos Simao Ferreira's 3D actuator-surface kernel).
#
# Functions: points(), calc_terms(), dynamic_stall() (Beddoes-Leishman, variant of the 2D-code routine),
# actuator_cylinder(). Used by vawt_engine.py (import actuator_cylinder_3D as ac).
# Coordinates: x streamwise, y cross-flow, z vertical; all lengths / R, velocities / U_inf.
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
plt.style.use('ggplot')
import os

# Control points of a straight (non-coned) actuator cylinder, normalised coordinates.
# Inputs: n number of azimuthal (and here also height) elements; f > 1 evaluation factor that moves the
# evaluation points slightly off the surface (avoids the kernel singularity on the cylinder); r radius (=1);
# height cylinder height (normalised); dheight height step.
# Returns: theta element-centre azimuths [rad] (n,), x = -r*sin(theta), y = r*cos(theta) points on the
# cylinder (theta = 0 at (0, r); x streamwise), z element-centre heights, and xe, ye, ze = f*(x, y, z)
# evaluation points. The commented block below is an earlier (abandoned) attempt to pre-integrate
# 3D influence matrices per element, analogous to the 2D AC influence matrices of actuator_cylinder_x.py.
def points(n, f, r, height, dheight):
    #To define the control points (discretising theta and height)
    d_theta = 2*np.pi/n  # azimuthal step [rad]
    theta = np.arange(d_theta/2, 2*np.pi, d_theta)      #arange = start, stop, step  # element-centre azimuths [rad], theta = 0 at (x, y) = (0, r)
    
    x = -r*np.sin(theta)  # streamwise coordinate of the cylinder points [-]
    y = r*np.cos(theta)  # cross-flow coordinate of the cylinder points [-]
    
    z = np.arange(dheight/2, height, dheight)  # element-centre heights [-]
    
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

    
# 3D point-force kernel in the form taken from the literature ('Implementation from Paper' in later files),
# WITHOUT element area and WITHOUT core regularisation. Target (xe, ye, ze), force point (x0, y0, z0),
# normalised force per unit area (qx, qy, qz) / (rho*U_inf^2). Returns induced (u, v, w) / U_inf:
#   u = -1/(4 pi) (qx x + qy y + qz z)/R^3
#   v = -1/(4 pi) qx y/R^3 + 1/(4 pi) qy [(R^2 - y^2)(R - x) + y^2 R]/(R^3 (R-x)^2) + 1/(4 pi) qz z y (2R - x)/(R^3 (R-x)^2)
#   w = same with (y, qy) <-> (z, qz)
# NOTE: for the 'diagonal' terms (qy -> v, qz -> w) this is NOT algebraically equal to the kernel of the later files:
# Carlos Simao Ferreira's form reduces to qy [(y^2 - R^2)(R - x) + y^2 R]/(4 pi R^3 (R-x)^2), i.e. (y^2 - R^2) where
# this function has (R^2 - y^2) (the commented 'paper' form in AC_functions.actuator_surface_3d has (y^2 - R^2)).
# The u component and the cross terms (qx -> v, w; qz -> v; qy -> w) agree. Checked numerically in the review.
# Later files replace this function by Carlos' rearranged, regularised form (author's remark there: the paper form
# is numerically unstable close to the actuator surface).
def calc_terms(xe, ye, ze, x0, y0, z0, qx, qy, qz):
    #Now to find the influence coefficients/matrices

    x = xe - x0
    y = ye - y0
    z = ze - z0
    
    R = np.sqrt(x**2 + y**2 + z**2)
    
    mx = -1/(4*np.pi)*(qx*x+ qy*y + qz*z)/R**3  #+ qx
    
    my = -1/(4*np.pi)*qx*y/R**3 \
        + 1/(4*np.pi)*qy*((R**2 - y**2)*(R - x) + y**2*R)/(R**3*(R - x)**2)\
        + 1/(4*np.pi)*qz*z*y*(2*R - x)/(R**3*(R - x)**2) #+ qy
    
    mz = -1/(4*np.pi)*qx*z/R**3 \
        + 1/(4*np.pi)*qz*((R**2 - z**2)*(R - x) + z**2*R)/(R**3*(R - x)**2) \
        + 1/(4*np.pi)*qy*z*y*(2*R - x)/(R**3*(R - x)**2) #+ qz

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
    
    
#Actuator Cylinder calculation
# 3D actuator-cylinder (AC) solution for ONE horizontal slice of a VAWT - EXPLORATORY extension of the
# 2D AC (actuator_cylinder_x.py, Madsen's modified linear solution) towards a 3D surface with a vertical
# load component for coned blades. Called by vawt_engine.model() for every height element.
# Inputs:  b number of blades; tsr local tip-speed ratio omega*r/U_inf [-]; c_r chord/radius [-];
#          ang_norm angle between the blade element and the vertical (cone angle) [rad];
#          polar static polar DataFrame (columns alpha [deg], cl, cd, cm); n number of azimuthal elements;
#          polar_pitch blade pitch added to the angle of attack [deg] (scalar or (n,));
#          theta_p structural pitch [rad] (overwritten with 0 below); tip_correction divisor of the induction
#          (1 = none); rho air density [kg/m^3]; ds_flag 1 = Beddoes-Leishman dynamic stall.
# Returns: ct, cp of the slice [-] (nan if not converged), theta [deg], alpha [deg], fn, ft normal/tangential
#          force per unit span normalised with U_inf = r = 1 (multiply by U_inf^2*R for N/m) and pitching
#          moment mp, plus a dict 'data'.
# Everything is non-dimensional: r = 1, U_inf = 1.
# NOTE (exploratory state): the induced velocities wx, wy, wz are carried as (n, n, n) arrays through numpy
# broadcasting and the influence integral pairs sources and targets element-wise (see below), so the result
# is not a verified 3D AC solution; scalar outputs are taken from index [0][0].
def actuator_cylinder(b, tsr, c_r, ang_norm, polar, n, polar_pitch = 0, theta_p = 0, tip_correction = 1, rho = 1.225, ds_flag = 0):

    r = 1 #normalised radius
    u_inf = 1
    chord = r*c_r  # normalised chord c/R [-]
    omega = tsr*u_inf/r  # normalised rotational speed (= tsr since U_inf = r = 1)
    vx = 0
    vy = 0
    vz = 0
    vt = 0
    vn = 0
    v_rel = 0
    d_alpha = 0
    theta_p = 0  # overwrites the theta_p argument
    relax = 0.75   # under-relaxation weight of the previous iteration

    #Azimuthal angle and integrand matrices
    #theta = np.zeros(n)

    #Loop conditions
    tol = 1e-3  # convergence tolerance on the induced velocities
    dx = np.ones(n)
    dy = np.ones(n)
    max_iter = 1000  # maximum number of iterations
    iter = 0

    # Induced velocities / U_inf (wx, wy, wz) and previous-iteration values (_o) for the relaxation.
    #Initiating variables

    wx = np.zeros([n,n,n])
    wy = np.zeros([n,n,n])
    wz = np.zeros([n,n,n])
    wx_o = np.zeros([n,n,n])
    wy_o = np.zeros([n,n,n])
    wz_o = np.zeros([n,n,n])
    fn = 0.0
    ft = 0.0
    ct = 0.0
    ka = 0.0
    c_norm = 0.0
    c_tan = 0.0
    cl = 0.0
    cd = 0.0
    v_rel = 0.0
    height = 1   #Normalised height
    dheight = height/n  # height step [-]
    f = 1.05        #evaluation factor for point (to avoid singularity issues for at the edge of the AC)
    
    #obtaining discretized theta, and integrand matriced for the induced velocity
    # Control points; time = theta/omega is the non-dimensional time used only by the dynamic-stall model.
    theta, x, y, z, xe, ye, ze = points(n, f, r, height, dheight)
    time = theta/omega
    
    #Dynamic Stall constants (from Beddoes-Leishman model)
    Tp = 0.8      # peak pressure - cn lag (number from delphine, replace with 0.8)
    Tf = 5         # Boundary layer = peak pressure lag (replace with 5)  # trailing-edge separation lag Tf [semichords]
    Tv = 5         # vortex decay constant (replace with 5)  # vortex decay time constant Tv [semichords]
    Tvl = 5        # trailing edge position, in semichords (replace with 5), or calculate better  # vortex passage time Tvl [semichords]
    consts = {'Tp': Tp, 'Tf': Tf, 'Tv': Tv, 'Tvl': Tvl}
    
    

    # Fixed-point iteration on the induced velocities (Madsen's AC: loads -> volume forces -> induction).
    while(np.any(dx>tol) or np.any(dy>tol)) and (iter < max_iter):
        #loop to iterate the induced velocites
        
        #velocites in cartesian
        vx = u_inf + omega*r*np.cos(theta) + u_inf*wx   #Velocity in X = ambient + component of rotation + induced
        vy = u_inf*wy + omega*r*np.sin(theta)          #Velocity in Y = ambient (0) + component of rotation + induced
        vz = u_inf*wz
        
        # Velocity triangle. Tangential and normal (blade-normal, inwards) components; for a coned element the
        # normal component is tilted by ang_norm, so the vertical induced velocity vz contributes:
        #   vn = (vx sin(theta) - vy cos(theta)) cos(ang_norm) - vz sin(ang_norm)
        #Tangential and Normal velocities
        vt = vx*np.cos(theta) + vy*np.sin(theta)        #Tangential 
        vn = (vx*np.sin(theta) - vy*np.cos(theta))*np.cos(ang_norm) - vz*np.sin(ang_norm)        #Normal (acts inwards as can be seen from velocity diagram)
        # Z component acts along the normal to the cylinder - which gives additional  

        v_rel = np.sqrt(vt**2 + vn**2) #+ vz**2)


        # Angle of attack alpha = atan(vn/vt) - theta_p [rad]; d_alpha includes the blade pitch [deg] for the polar lookup.
        # Sign of polar_pitch (same velocity triangle as the 2D code): alpha > 0 where the relative flow has an inward
        # component (upwind half), so a positive value raises the upwind angle of attack = leading edge towards the axis.
        #pitch of blade
        alpha = np.arctan(vn/vt) - theta_p
        d_alpha = np.rad2deg(alpha) + polar_pitch
        
        #Finding normal and tangential loads via interpolation
        if ds_flag == 1:
            cl, cd = dynamic_stall(alpha, time, chord, v_rel, polar, consts) 
        else:
            cl = np.interp(d_alpha, polar.alpha, polar.cl)  # static lift coefficient [-]
            cd = np.interp(d_alpha, polar.alpha, polar.cd)  # static drag coefficient [-]
        cm = np.interp(d_alpha, polar.alpha, polar.cm)  # pitching-moment coefficient [-]

        # Lift and drag per unit span (normalised, U_inf = 1).
        lift = 1/2*rho*v_rel**2*chord*cl
        drag = 1/2*rho*v_rel**2*chord*cd
        #downwash = 0.5*rho*vz**2*chord   ##### PLACEHOLDER FORMULATION. NOT TRUE.
    
        
        #tangential and normal forces are obtained from the component diagram using pitch angle
        
        c_tan = cl*np.sin(alpha) - cd*np.cos(alpha)  # tangential force coefficient (positive = driving) [-]
        c_norm = cl*np.cos(alpha) + cd*np.sin(alpha)  # normal force coefficient [-]
        
        ft = lift*np.sin(alpha) - drag*np.cos(alpha)  # tangential force per unit span (normalised)
        fn = lift*np.cos(alpha) + drag*np.sin(alpha)  # normal force per unit span (normalised)
        mp = 0.5 * rho * v_rel ** 2 * chord**2 * cm  # pitching moment per unit span (normalised)

        # Normalised volume forces of the AC (Madsen): Q = B*F/(2*pi*r*rho*U_inf^2).
        #   qt = -B (fn sin(theta_p) + ft cos(theta_p)) / (2 pi rho U^2 r) / cos(ang_norm)
        #   qn =  B (fn cos(theta_p) - ft sin(theta_p)) / (2 pi rho U^2 r)
        # NOTE: only qt is divided by cos(ang_norm), exactly as in the 2D code (actuator_cylinder_x.py). There the loads are
        # per unit HEIGHT of the slice: 1/cos converts blade span to height, and for qn this factor cancels against the cos
        # projection of the blade-normal force onto the horizontal plane. In the 3D projection below, qn is instead split into
        # qn*cos (horizontal) and qn*sin (vertical), i.e. treated as a load per unit surface area, for which qt would not
        # need the 1/cos. The two conventions are mixed here (exploratory state).
        #from here forces need to be calculated to find loading on each element as q (volume force)

        qt = -b*(fn*np.sin(theta_p) + ft*np.cos(theta_p))/(2*np.pi*rho*u_inf**2*r)/np.cos(ang_norm)
        qn = b*(fn*np.cos(theta_p) - ft*np.sin(theta_p))/(2*np.pi*rho*u_inf**2*r)

        # Thrust coefficient of the slice C_T = Int_0^2pi (qn sin(theta) + qt cos(theta)) dtheta and the induction
        # factor from the HAWC2 polynomial a(C_T) (includes the Glauert-type high-thrust correction);
        # ka = 1/(1-a) is the correction of Madsen's modified linear solution.
        #Thrust coeff
        ct = np.trapz(qn*np.sin(theta) + qt*np.cos(theta), theta)
        a = 0.0892*ct**3 + 0.0544*ct**2 + 0.2511*ct - 0.0017   #uses both Ct=4a(1-a) as well as the glauert correction for a>0.5
                                                               # was implemented in the HAWC2 code
        ka = np.abs(1/(1-a))  # slice-specific modified-linear-solution correction factor

        # Cartesian volume-force components incl. a vertical component qz = qn sin(ang_norm) for coned blades.
        # NOTE: qn and qt are both projected with (sin(theta), cos(theta)). With the geometry of points() (x = -r sin, y = r cos)
        # the outward radial direction is (-sin, cos) and the tangential direction (cos, sin), and the C_T integrand above
        # implies a streamwise force on the flow of -(qn sin(theta) + qt cos(theta)). The projection coded here is therefore
        # not consistent with the 2D AC convention (sign of qx; qt applied along the radial direction).
        # Body Forces to be used for the integration scheme in AC model
        qx = qn*np.sin(theta)*np.cos(ang_norm) + qt*np.sin(theta)
        qy = qn*np.cos(theta)*np.cos(ang_norm) + qt*np.cos(theta)
        qz = qn*np.sin(ang_norm)  # vertical volume force (coned blades)
         
        # Surface grid for the influence integral. NOTE: here xac = r cos(theta), yac = r sin(theta), i.e. rotated
        # by 90 deg with respect to points() (x = -r sin, y = r cos).
        # #To find induced velocities on the overall flowfield(wx would be updated with effect of cylinder regions)
        thetaac, zac = np.meshgrid(theta, ze)
        xac = r*np.cos(thetaac)
        yac = r*np.sin(thetaac)
        #Integration
        # for i in np.arange(n):
        #     for j in np.arange(n):
        #         for k in np.arange(n):
        #             wx_temp, wy_temp, wz_temp = calc_terms(xe[i], ye[j], ze[k], x, y, z, qx, qy, qz)   # calculates temp variables to be integrated for surface section
        #             wx[i,j,k] = np.trapz(np.trapz(np.trapz(wx_temp, z), y), x)
        #             wy[i,j,k] = np.trapz(np.trapz(np.trapz(wy_temp, z), y), x)
        #             wz[i,j,k] = np.trapz(np.trapz(np.trapz(wz_temp, z), y), x) 


        # Influence of the loaded surface: kernel evaluated with the surface grid as targets and the 1D control-point
        # arrays (x, y, z) as sources; numpy pairs source j with grid column j (element-wise broadcasting), unlike the
        # full triple loop commented above. Then trapezoidal integration over arc length r*theta and height.
        wx_temp, wy_temp, wz_temp = calc_terms(xac, yac, zac, x, y, z, qx, qy, qz)   # calculates temp variables to be integrated for surface section
        wx = np.trapz(np.trapz(wx_temp, r*thetaac), zac[:,0])
        wy = np.trapz(np.trapz(wy_temp, r*thetaac), zac[:,0])
        wz = np.trapz(np.trapz(wz_temp, r*thetaac), zac[:,0])
        
        # Commented: the 2D AC 'jump' terms (wake / inside-cylinder source terms) - not yet implemented in 3D.
        #induced velocity due to cylinder (the two additional source terms)
        #f>1 = Region 3
        #f<1 = Region 2 (upwind and downwind cycles have different equations)

        # if f>1:
        #     # for i in np.arange(int(n/2), n):
        #     #     for j in np.arange(int(n/2), n):
        #     #         wx[i,j,0:n] = wx[i,j,0:n] + qn[i,j,0:n] - qn[n - i,n - j,0:n]
        #     wx[int(n/2):n] = wx[int(n/2):n] + qn[int(n/2):n] - qn[n - int(n/2):n]
        # elif f<1:
        #     for i in np.arange(0,int(n/2)):
        #         for j in np.arange(0,int(n/2)):
        #             wx[i,j,0:n] = wx[i,j,0:n] + qn[i,j,0:n]
        #     for i in np.arange(int(n/2), n):
        #         for j in np.arange(int(n/2), n):
        #             wx[i,j,0:n] = wx[i,j,0:n] - qn[n - i, n - j,0:n]

        # Modified linear solution: scale induction by ka = 1/(1-a); optional tip-loss division.
        wx = ka*wx/tip_correction
        wy = ka*wy/tip_correction
        wz = ka*wz/tip_correction
        
        # Under-relaxation (relax = 0.75 weight on the old value) and convergence check.
        #Relaxation factor
        wx = ((1 - relax) * wx + relax * wx_o)
        wy = ((1 - relax) * wy + relax * wy_o)
        wz = ((1 - relax) * wz + relax * wz_o)
        
        dx = abs(wx - wx_o)
        dy = abs(wy - wy_o)
        dz = abs(wz - wz_o)
        wx_o = wx
        wy_o = wy
        wz_o = wz
        iter += 1
        #print(iter)
    #End While
    # Tangential and normal induced velocities (computed but not returned).
    wt = wx*np.cos(theta) + wy*np.sin(theta)     #Tangential induced velocity 
    wn = wx*np.sin(theta) - wy*np.cos(theta)
    
    # Power coefficient of the slice: C_P = 1/(2 pi) Int B (ft cos(theta_p) + fn sin(theta_p)) omega r
    # / (0.5 rho 2r U^3) dtheta, i.e. normalised with the slice's projected width 2r.
    # NOTE: the 2D code divides this integrand by cos(ang_norm) (blade span per unit height); that factor is absent here.
    if iter < max_iter: # means it has converged
        temp = b * ((ft * np.cos(theta_p) + fn * np.sin(theta_p)) * omega * r) / (0.5 * rho * 2 * r * u_inf**3)
        cp = 1 / (2 * np.pi) * np.trapz(temp, theta)
        
        # Reduce the broadcast (n, n, n)-shaped results to one azimuthal distribution / scalar.
        a = a[0][0]
        cp = cp[0][0]
        ct = ct[0][0]
        cl = cl[:][0][0]
        cd = cd[:][0][0]
        cm = cm[:][0][0]
        d_alpha = d_alpha[:][0][0]
        fn = fn[:][0][0]
        ft = ft[:][0][0]
        mp = mp[:][0][0]
        print('ct ',ct)
        print('cp', cp)
    else:
        print('dx', max(dx))
        print('dy', max(dy))
        print('dz', max(dz))
        print('ct ',ct)
        cp = np.nan 
        ct = np.nan
    # End if
    
    #Normal induced velocity
    data = {'ct': ct, 'cp': cp, 'theta': np.rad2deg(theta), 'alpha': d_alpha, 'c_norm': c_norm,'cl': cl, 'cd': cd, 'v_rel': v_rel, 'c_tan': c_tan}
    
    return ct, cp, np.rad2deg(theta), d_alpha, fn, ft, mp, data

# Stand-alone test: straight-bladed (ang_norm = 0) rotor with lab-scale X-Rotor-like data
# (2 blades, lambda = 4, c = 0.075 m, D = 1.5 m, U_inf = 4 m/s: same values as the lab-scale X-Rotor of WES 2025,
# but this test is not linked to that publication).
# NOTE: needs 'polars/NACA0021_Re1p5e7n6.xls' (Excel polar with columns alpha, cl, cd, cm) relative to the
# working directory; this folder is not part of the repository.
if __name__ == '__main__':
    blades = 2  # number of blades
    tsr = 4  # tip-speed ratio [-]
    chord = .075  # chord [m]
    diameter = 1.5  # rotor diameter [m]
    height = 1.5  # rotor height [m]
    radius = diameter/2
    c_r = chord / radius  # chord/radius [-]
    # c_r = 0.14
    n_elements = 36  # azimuthal elements
    # theta_1 = np.linspace(0,2*np.pi,n_elements)
    # pitch = np.deg2rad(10) * np.sin(theta_1 + np.pi/2)
    pitch = np.deg2rad(0)  # blade pitch [rad] (not passed to actuator_cylinder below)
    # Read in a polar
    cd = os.getcwd()

    u_inf = 4  # freestream velocity [m/s] (not used: the AC is non-dimensional)

    DSFlag = 0            # Dynamic Stall Flag
    a = 0
    b = 0
    # polarname = 'NACA_0021_T1_Re0.100_M0.00_N9.0_360_M.dat'
    filename = 'polars/' + 'NACA0021_Re1p5e7n6.xls'
    #polars = pd.read_csv(filename)
    polar = (pd.read_excel(filename))
    #b, tsr, c_r, ang_norm, polar, n, polar_pitch = 0, theta_p = 0, tip_correction = 1, rho = 1.225, ds_flag = 0)
    a, b, __, __, __, __, __, __ = actuator_cylinder(blades, tsr, c_r, 0, polar, n_elements)  # returns ct (a) and cp (b) of the slice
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