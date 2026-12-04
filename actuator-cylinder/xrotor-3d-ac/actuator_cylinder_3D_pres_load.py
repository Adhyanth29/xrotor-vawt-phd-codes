# actuator_cylinder_3D_pres_load.py - EXPLORATORY test of the 3D actuator-surface induction with a PRESCRIBED load.
#
# Second stage of the author's 3D actuator-cylinder (AC) exploration for the X-Rotor (after actuator_cylinder_3D.py).
# The 'paper' form of the 3D point-force kernel was replaced by Carlos Simao Ferreira's regularised form
# (calc_terms, cf. 'Carlos AC Code/3D AC/actuatorcylinder.py'), and actuator_cylinder() was turned into a test
# driver: a half cylinder (height 4 R) carrying a uniform prescribed load (C_T = 8/9) is discretised into
# 144 x 144 elements and the induced velocity is evaluated and plotted on an x-z plane (y = 0.5).
# The blade-element / AC iteration of actuator_cylinder_3D.py is kept only as commented code.
# Not linked to a publication (exploratory / internal analysis). Coordinates: x streamwise, y cross-flow, z vertical, lengths / R,
# velocities / U_inf, loads / (rho*U_inf^2).
#
# Depends on AC_functions.py (imported as acf; used only in commented plots). Run: python actuator_cylinder_3D_pres_load.py
# (needs the polar file referenced in the __main__ block; ends with a NameError, see actuator_cylinder).
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
plt.style.use('ggplot')
import time
import os
import AC_functions as acf
from mpl_toolkits.mplot3d import Axes3D

# Control points of a straight actuator cylinder (same as actuator_cylinder_3D.points, but theta now runs
# up to and including ~2*pi and z is centred on 0: z from -height/2 to +height/2). Not called in the active code.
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

    
# Regularised 3D point-force kernel in Carlos Simao Ferreira's rearranged form (same expressions as
# AC_functions.actuator_surface_3d). Target (xe, ye, ze); force element(s) at (x0, y0, z0) (arrays allowed);
# normalised force per unit area (qx, qy, qz) / (rho*U_inf^2); 'area' element area (callers pass 1 and multiply
# the sum by dheight*d_theta*r afterwards); corenormalization small shift avoiding 0/0.
# Returns the induced velocities (mx, my, mz) / U_inf. Freestream along +x; singular on the downstream
# half-line through each element (R - x -> 0).
def calc_terms(xe, ye, ze, x0, y0, z0, qx, qy, qz, area, corenormalization = 10e-15):
    

    #Now to find the influence coefficients/matrices

    # Relative position target - element.
    x = xe - x0
    y = ye - y0
    z = ze - z0
    
    # normalize core for issues of divide-by-zero
    
    # Shift coordinates away from zero by ~corenormalization (sign(0) = 0 -> +eps) to avoid 0/0.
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
    # u = A [ -qx x/(4 pi R^3) + (qy y + qz z) x/(4 pi R^3 (R-x)) + (qy y + qz z)(x/R - 1)/(4 pi R (R-x)^2) ]
    # v = A [ -qx y/(4 pi R^3) - qy/(4 pi R (R-x)) + (qy y + qz z) y/(4 pi R^3 (R-x)) + (qy y + qz z) y/(4 pi R^2 (R-x)^2) ]
    # w = same as v with (y, qy) -> (z, qz)
    mx = (-qx*x/(4*np.pi*(R)**(3))+(qy*y+qz*z)*x/(4*np.pi*(R)**(3)*(R-x))+(qy*y+qz*z)*(x/R-1)/(4*np.pi*R*(R-x)**2))*area
    
    my = (-qx*y/(4*np.pi*(R)**(3))-qy/(4*np.pi*R*(R-x))+(qy*y+qz*z)*y/(4*np.pi*R**(3)*(R-x))+(qy*y+qz*z)*y/(4*np.pi*R**2*(R-x)**2))*area
        
    mz = (-qx*z/(4*np.pi*R**(3))-qz/(4*np.pi*R*(R-x))+(qy*y+qz*z)*z/(4*np.pi*R**(3)*(R-x))+(qy*y+qz*z)*z/(4*np.pi*R**2*(R-x)**2))*area
                    
    return mx, my, mz
    
    
# 2D actuator-surface element (Carlos Simao Ferreira), copy of AC_functions.actuator_surface_2d: pressure and
# velocity at (xt, yt) induced by force per unit area (fx, fy) at (eta, zeta) on an element of size 'area';
# potential part only. Not used in the active code (only in commented single-point 2D comparisons).
def actuator_surface(xt,yt,eta,zeta,fx,fy,area, corenormalization = 10e-15):
    # this function calculates the pressure and velocity field at a point xt,yt
    # induced by a force distribution per unit area fx,fy located at point eta,zeta in a element with area

    p = -1/(2*np.pi)*(-fx*(xt-eta)-fy*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area
    
    u = -1/(2*np.pi)*(+fx*(xt-eta)+fy*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area
    
    v = -1/(2*np.pi)*(-fy*(xt-eta)+fx*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area

    return p,u,v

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
   

# Return the element of the sorted array closest to value. NOTE: uses 'math', which is not imported in this
# file (would raise NameError if called; it is not called here).
def find_nearest(array,value):
    idx = np.searchsorted(array, value, side="left")
    if idx > 0 and (idx == len(array) or math.fabs(value - array[idx-1]) < math.fabs(value - array[idx])):
        return array[idx-1]
    else:
        return array[idx]
    
    
#Actuator Cylinder calculation
# TEST DRIVER (despite its name): induced velocity field of a half cylinder carrying a PRESCRIBED uniform load,
# computed with the 3D kernel calc_terms and plotted on an x-z plane. Used to check the 3D actuator-surface
# induction against the 2D AC solution before coupling it to blade loads. All arguments are ignored
# (n is overwritten); the AC iteration, dynamic stall and blade-load parts are commented out.
# NOTE: the final 'data' dict references names (cp, d_alpha, c_norm, cl, cd, v_rel, c_tan, fn, ft, mp) that
# are not defined in the active code, so the function raises NameError after the plots are shown.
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
    # Azimuthal and vertical resolution of the loaded surface.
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
    height = 4   #Normalised height
    dheight = height/n_height  # height step [-]
    f = 1.01         #evaluation factor for point (to avoid singularity issues for at the edge of the AC)
    
    #obtaining discretized theta, and integrand matriced for the induced velocity
    #theta, x, y, z, xe, ye, ze = points(n, f, r, height, dheight)
    #time = theta/omega


    # # # # Actuator Cylinder parameters
    # # # theta1 = 0
    # # # theta2 = 1*np.pi
    # # # d_theta = (theta2-theta1)/n
    # # # theta = np.arange(theta1, theta2 + d_theta/2, d_theta)
    # # # #z = np.arange(-height/2, height/2*(1+0.5/n_height), dheight)
    # # # z = np.arange(0, height*(1+0.5/n_height), dheight)
    
    # Test geometry: half cylinder theta in [-pi/2, pi/2] with x = -r sin(theta), y = r cos(theta), i.e. the half
    # with y >= 0, from x = +r to x = -r; z from -height/2 to +height/2.
    # Test cylinder parameters
    theta1 = -0.5*np.pi  # start azimuth [rad]
    theta2 = 0.5*np.pi  # end azimuth [rad]
    d_theta = (theta2-theta1)/n  # azimuthal step [rad]
    theta = np.arange(theta1, theta2 + d_theta/2, d_theta)  # azimuths incl. both ends [rad], shape (n+1,)
    z = np.arange(-height/2, height/2*(1+0.5/n_height), dheight)  # heights from -height/2 to height/2 [-], shape (n_height+1,)
    #z = np.arange(0, height*(1+0.5/n_height), dheight)    
    
    ### For single point test
    # anglet = 90*np.pi/180
    # xe = -1.1*r*np.sin(anglet)
    # ye = 1.1*r*np.cos(anglet)
    # ze = 11
    
    ### For induction of entire cylinder
    # Azimuths for a scan around the cylinder (only used by the commented 'radial coordinates' block below).
    anglet = np.arange(0, 1*theta2, d_theta)
    ze = f*z  # evaluation heights (f*z)
    
    # #Dynamic Stall constants (from Beddoes-Leishman model)
    # Tp = 0.8      # peak pressure - cn lag (number from delphine, replace with 0.8)
    # Tf = 5         # Boundary layer = peak pressure lag (replace with 5)
    # Tv = 5         # vortex decay constant (replace with 5)
    # Tvl = 5        # trailing edge position, in semichords (replace with 5), or calculate better
    # consts = {'Tp': Tp, 'Tf': Tf, 'Tv': Tv, 'Tvl': Tvl}
    
    
    
    # Prescribed loading (no blade aerodynamics): C_T = 8/9 (Betz-optimal value of 1D momentum theory).
    #Prescribed loading of CT and the rest will be performed
    #Thrust coeff
    ct = 8/9  # prescribed thrust coefficient [-]
    #a = 0.0892*ct**3 + 0.0544*ct**2 + 0.2511*ct - 0.0017   #uses both Ct=4a(1-a) as well as the glauert correction for a>0.5
                                                            # was implemented in the HAWC2 code
    #ka = np.abs(1/(1-a))
        
    # Surface grid of the loaded half cylinder: rows = heights z, columns = azimuths theta.
    # #To find induced velocities on the overall flowfield(wx would be updated with effect of cylinder regions)
    thetaac, zac = np.meshgrid(theta, z)  # grids of shape (n_height+1, n+1)
    xac = -r*np.sin(thetaac)  # streamwise coordinate of the surface [-]
    yac = r*np.cos(thetaac)  # cross-flow coordinate of the surface [-]
    
    # Normalised force per unit area on the surface. Active choice: qx = 0, qz = 0 and a uniform cross-flow load
    # qy = (yac/r)*ct*0.5/2*2/yac = ct/2 (yac/yac = 1), i.e. a wing-like lateral load on the half cylinder.
    # Body Forces to be used for the integration scheme in AC model
    qx = xac/r*ct*0.5/2 * 0  # streamwise load: switched off (* 0)
    qy = yac/r*ct*0.5/2 * 2/yac  # uniform cross-flow load = ct/2
    qz = zac*ct*0  # vertical load: switched off (* 0)

    # Wall-clock timer for the influence computation.
    time1 = time.time()
    # wx = np.zeros([len(anglet), len(z)])
    # wy = np.zeros([len(anglet), len(z)])
    # wz = np.zeros([len(anglet), len(z)])
    
    # # # # # # # # # U = np.ones([50, 50, len(z) + 10])
    # # # # # # # # # V = np.zeros([50, 50, len(z) + 10])
    # # # # # # # # # W = np.zeros([50, 50, len(z) + 10])
    
    # Target-point coordinate ranges (normalised by R).
    X = np.linspace(-2, 2, 40)  # streamwise target coordinates [-]
    Y = np.linspace(-2, 2, 40)  # cross-flow target coordinates [-] (unused in the active test)
    Z = np.linspace(-5, 5, 40)  # vertical target coordinates [-]


    # Commented alternatives kept by the author: single-point test, line test, z-plane field (each followed by the
    # linear-theory 'jump' terms -ct/4 inside / -ct/2 in the wake for a uniformly loaded AC), 3D field and plots.
    # # # # #Single point tests
    # # # # xe = -0.5*f
    # # # # ye = 0.9*f
    # # # # ze = 0
        
    # # # # wx_temp, wy_temp, wz_temp = calc_terms(xe, ye, ze, xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables to be integrated for surface section
    # # # # wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe, ye, ze, -xac, yac, zac, qx, -qy, qz, 1)
    
    # # # # wx = np.sum(wx_temp+wx_temp2*0)*dheight*d_theta*r
    # # # # wy = np.sum(wy_temp+wy_temp2*0)*dheight*d_theta*r
    # # # # wz = np.sum(wz_temp+wz_temp2*0)*dheight*d_theta*r
    
    # # # # print('Wx:', wx, 'Wy:', wy)
    # # # # print('R:', xe**2 + ye**2)
    
    # # # # # #2D Solution comparion for single point tests
    # # # # # __, wx2d_temp, wy2d_temp = actuator_surface(xe,ye,xac[0,:],yac[0,:],qx[0,:],qy[0,:],1, corenormalization = 10e-15)
    # # # # # __, wx2d_temp2, wy2d_temp2 = actuator_surface(xe,ye,-xac[0,:],yac[0,:],qx[0,:],-qy[0,:],1, corenormalization = 10e-15)
    # # # # # wx2d = np.sum(wx2d_temp+wx2d_temp2*0)*d_theta*r
    # # # # # wy2d = np.sum(wy2d_temp+wy2d_temp2*0)*d_theta*r
    
    # # # # # print('Wx2D:', wx2d, 'Wy2D:',wy2d)
    
    
    
    # # # # One-dimensional points test
    # # # xe = X*f
    # # # ye = 2*f
    # # # ze = height/2
    
    # # # wx = np.zeros(len(xe))
    # # # wy = np.zeros(len(xe))
    # # # wz = np.zeros(len(xe))
      
    # # # for i in np.arange(0, len(xe)):
    # # #     wx_temp, wy_temp, wz_temp = calc_terms(xe[i], ye, ze, xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables to be integrated for surface section
    # # #     wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe[i], ye, ze, -xac, yac, zac, qx, -qy, qz, 1)
        
    # # #     wx[i] = np.sum(wx_temp+wx_temp2*0)*dheight*d_theta*r
    # # #     wy[i] = np.sum(wy_temp+wy_temp2*0)*dheight*d_theta*r
    # # #     wz[i] = np.sum(wz_temp+wz_temp2*0)*dheight*d_theta*r
        
        
    # # # # # #     #Pressure jumps over the actuation surface
    # # # # # #     if xe[i] > -1 and xe[i] < 1:
    # # # # # #         wx[i] = wx[i] - ct/4
    # # # # # #     if xe[i] > 1:
    # # # # # #         wx[i] = wx[i] - ct/2
    
    # # # # # # #correcting for non-linear effects
    # # # # # # a_temp = 0.5 - 0.5*np.sqrt(1-ct)
    
    # # # # # # wx1= wx/(1-a_temp)
    # # # # # # # wy1 = wy/(1-a_temp)
    # # # # # # # wz1= wz/(1-a_temp)
    
    # # # # # # print('Wx:', wx, 'Wx1:', wx1 )
    
    # # # fig, ax = plt.subplots()
    # # # fig.set_tight_layout(True)
    # # # plt.plot(xe, 1+wx)
    # # # plt.plot(xe, wy)
    # # # acf.drawCirc(ax, radius=1, centX=0, centY=0, angle_=0, theta2_=1135, color_='black')
    
    # # # plt.xlabel("X")
    # # # plt.ylabel("Vel")
    # # # plt.show()
    
    
    
    
    
    
    
    # # # # # Flowfield over one-plane in Z
    # # # # xe = X*f
    # # # # ye = Y*f
    # # # # ze = 1
        
    # # # # wx = np.zeros([len(xe), len(ye)])
    # # # # wy = np.zeros([len(xe), len(ye)])
    # # # # wz = np.zeros([len(xe), len(ye)])
      
    # # # # for i in np.arange(0, len(xe)):
    # # # #     for j in np.arange(0, len(ye)):
    # # # #         wx_temp, wy_temp, wz_temp = calc_terms(xe[i], ye[j], ze, xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables to be integrated for surface section
    # # # #         wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe[i], ye[j], ze, -xac, yac, zac, qx, -qy, qz, 1)
            
    # # # #         wx[i][j] = np.sum(wx_temp+wx_temp2)*dheight*d_theta*r
    # # # #         wy[i][j] = np.sum(wy_temp+wy_temp2)*dheight*d_theta*r
    # # # #         wz[i][j] = np.sum(wz_temp+wz_temp2)*dheight*d_theta*r
            
            
    # # # #         R = np.sqrt(xe[i]**2 + ye[j]**2)
            
    # # # #         #Pressure jumps over the actuation surface
    # # # #         if  R < r:
    # # # #             wx[i][j] = wx[i][j] - ct/4
    # # # #         if R > r and xe[i] > 0 and abs(ye[j]) < r:
    # # # #             wx[i][j] = wx[i][j] - ct/2
                
    # # # # acf.contour_plot(X, Y, 1+np.transpose(wx), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_x/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')
    
    # # # # acf.contour_plot(X, Y, np.transpose(wy), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_y/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')
    
    # # # # acf.contour_plot(X, Y, np.transpose(wz), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_z/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')
    # # # # plt.show()
    
    
    # Active test: induced velocity on the plane y = 0.5 (x-z plane, normal to the cross-flow direction).
    # Flowfield over one-plane in Y
    xe = X*f  # targets slightly scaled by f
    ye = 0.5  # fixed cross-flow position of the plane [-]
    ze = Z*f
        
    wx = np.zeros([len(xe), len(ze)])  # induced streamwise velocity / U_inf, shape (len(X), len(Z))
    wy = np.zeros([len(xe), len(ze)])  # induced cross-flow velocity / U_inf
    wz = np.zeros([len(xe), len(ze)])  # induced vertical velocity / U_inf
      
    # Double loop over targets; each call evaluates the kernel for all surface elements, the sum times
    # dheight*d_theta*r approximates the surface integral. The second (mirrored) surface -xac with -qy is
    # computed but multiplied by 0, i.e. switched off.
    for i in np.arange(0, len(xe)):
        for j in np.arange(0, len(ze)):
            wx_temp, wy_temp, wz_temp = calc_terms(xe[i], ye, ze[j], xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables to be integrated for surface section
            wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe[i], ye, ze[j], -xac, yac, zac, qx, -qy, qz, 1)
            
            wx[i][j] = np.sum(wx_temp+wx_temp2*0)*dheight*d_theta*r
            wy[i][j] = np.sum(wy_temp+wy_temp2*0)*dheight*d_theta*r
            wz[i][j] = np.sum(wz_temp+wz_temp2*0)*dheight*d_theta*r
            
            
            # R = np.sqrt(xe[i]**2 + ye**2)
            
            # #Pressure jumps over the actuation surface
            # if  R < r and ze[j] >=0 and ze[j] <= 1:
            #     wx[i][j] = wx[i][j] - ct/4
            # if R > r and xe[i] > 0 and abs(ye) < r and ze[j] >=0 and ze[j] <= 1:
            #     wx[i][j] = wx[i][j] - ct/2
                
    # acf.contour_plot(X, Z, 1+np.transpose(wx), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_x/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')
    
    # acf.contour_plot(X, Z, np.transpose(wy), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_y/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')
    
    # acf.contour_plot(X, Z, np.transpose(wz), r, title=r'Velocity Field for straight rotor',bar_label=r'$V_z/V_{\infty}$ [-] at height = ' + str(ze),xlabel='x/R [-]', ylabel='y/R [-]')
    # plt.show()
    # plt.contour(X, Z, 1+np.transpose(wx), linewidths = 0)
    # Plots of wz, wy and 1 + wx (streamwise velocity / U_inf) on the x-z plane.
    fig, ax = plt.subplots()
    plt.contour(X, Z, np.transpose(wz), linewidths = 0)
    cs = plt.pcolormesh(X, Z, np.transpose(wz))
    fig.colorbar(cs, orientation='horizontal')
    
    fig, ax = plt.subplots()
    plt.contour(X, Z, np.transpose(wy), linewidths = 0)
    cs = plt.pcolormesh(X, Z, np.transpose(wy))
    fig.colorbar(cs, orientation='horizontal')
    
    fig, ax = plt.subplots()
    plt.contour(X, Z, 1+np.transpose(wx), linewidths = 0)
    cs = plt.pcolormesh(X, Z, 1+np.transpose(wx))
    fig.colorbar(cs, orientation='horizontal')
    plt.show()
    
    
    
    
    # # # #Radial coordinates for induction
    # # # for a in np.arange(0, len(anglet)):
    # # #     xe = -f*r*np.sin(anglet[a])
    # # #     ye = f*r*np.cos(anglet[a])
        
    # # #     for i in np.arange(0, len(z)):
    # # #         wx_temp, wy_temp, wz_temp = calc_terms(xe, ye, ze[i], xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables to be integrated for surface section
    # # #         wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe, ye, ze[i], -xac, yac, zac, qx, -qy, qz, 1)
            
    # # #         wx[a][i] = np.sum(wx_temp+wx_temp2)*dheight*d_theta*r
    # # #         wy[a][i] = np.sum(wy_temp+wy_temp2)*dheight*d_theta*r
    # # #         wz[a][i] = np.sum(wz_temp+wz_temp2)*dheight*d_theta*r
    
              
            
            
            
            
            
    # # # # # 3D Flowfield calculation       
    
    # # # xe = X*f
    # # # ye = Y*f
    # # # ze = Z*f
    
    # # # wx = np.zeros([len(xe), len(ye), len(ze)])
    # # # wy = np.zeros([len(xe), len(ye), len(ze)])
    # # # wz = np.zeros([len(xe), len(ye), len(ze)])
        
    # # # for i in np.arange(0, len(X)):
    # # #     print(i)
    # # #     for j in np.arange(0, len(Y)):
        
    # # #         for k in np.arange(0, len(Z)):
    # # #             wx_temp, wy_temp, wz_temp = calc_terms(xe[i], ye[j], ze[k], xac, yac, zac, qx, qy, qz, 1)   # calculates temp variables to be integrated for surface section
    # # #             wx_temp2, wy_temp2, wz_temp2 = calc_terms(xe[i], ye[j], ze[k], -xac, yac, zac, qx, -qy, qz, 1)
            
    # # #             wx[i][j][k] = np.sum(wx_temp+wx_temp2)*dheight*d_theta*r
    # # #             wy[i][j][k] = np.sum(wy_temp+wy_temp2)*dheight*d_theta*r
    # # #             wz[i][j][k] = np.sum(wz_temp+wz_temp2)*dheight*d_theta*r

    # # #             R = xe[i]**2 + ye[j]**2 + ze[k]**2
    # # #             #Pressure jumps over the actuation surface
    # # #             if  R < 1:
    # # #                 wx[i][j][k] = wx[i][j][k] - ct/4
    # # #             if R > 1 and xe[i] > 0 and abs(ye[j]) < 1 and abs(ze[k]) < 1:
    # # #                 wx[i][j][k] = wx[i][j][k] - ct/2                
                
    
    time2 = time.time()
    
    
    # # # # Contour Plot
    # # # Xac, Yac= np.meshgrid(X, Y)
    # # # cp = acf.contour_plot(Xac, Yac, np.transpose(U[:,:,5]), 1, title=r'Velocity Field', bar_label=r'$V_x/V_{\infty}$ [-]',xlabel='x/R [-]', ylabel='y/R [-]')
    # # # #plt.quiver(Xac, Yac, Zac, 1+np.transpose(wx), np.transpose(wy), np.transpose(wz), length=0.1)
    # # # #plt.Circle((0,0), 1, fill = False, linestyle = '--')
    # # # plt.xlabel('X')
    # # # plt.ylabel('Y')
    # # # plt.zlabel('Z')
    # # # plt.show()
    
    # # # #Plot interpolated values
    # # # # # levels=np.linspace(np.nanmin(vz.flatten()), np.nanmax(vz.flatten()), 20, dtype='object')
    # # # fig2 = plt.figure()
    # # # ax2=fig2.add_subplot(111,projection='3d') #,projection='3d'
    # # # sc2=ax2.contourf(Xac, Yac, U[:,:,15], zdir='z', offset=float(Z[15]), cmap='RdBu_r', vmin=np.nanmin(U.flatten()), vmax=np.nanmax(U.flatten()))
    # # # scb2=fig2.colorbar(sc2, ax=ax2, label=r'$\omega_z$')
    # # # # scb2.ax.tick_params(labelsize=11)
    # # # ax2.view_init(elev=45, azim=30)
    # # # ax2.set_box_aspect([1,1,1])
    # # # ax2.invert_xaxis()
    # # # ax2.invert_yaxis()
    # # # ax2.set_xlabel('X')
    # # # ax2.set_ylabel('Y')
    # # # ax2.set_zlabel('Z')
    # # # ax2.set_zlim3d(Z.all()-0.2, Z.all()+ 0.2)

    # # # plt.show()
    # wx = np.trapz(np.trapz(wx_temp, r*thetaac), zac[:,0])
    # wy = np.trapz(np.trapz(wy_temp, r*thetaac), zac[:,0])
    # wz = np.trapz(np.trapz(wz_temp, r*thetaac), zac[:,0])
        # wx_temp = np.sum(wx_temp)
        # wy_temp = np.sum(wx_temp)
        # wz_temp = np.sum(wx_temp)
        # wx_temp2 = np.sum(wx_temp)
        # wy_temp2 = np.sum(wx_temp)
        # wz_temp2 = np.sum(wx_temp) 
        
    
    
    print(time2-time1)  # elapsed time of the influence computation [s]
    


    # Commented: remaining steps of the AC iteration (induction scaling, relaxation, Cp/Ct), not used in this test.
    # wx = ka*wx/tip_correction
    # wy = ka*wy/tip_correction
    # wz = ka*wz/tip_correction
    
    # #Relaxation factor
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
    # # End if
    
    # vx = u_inf + wx
    # vy = wy
    # vz = wz
    
    #Normal induced velocity

    data = {'ct': ct, 'cp': cp, 'theta': np.rad2deg(theta), 'alpha': d_alpha, 'c_norm': c_norm,'cl': cl, 'cd': cd, 'v_rel': v_rel, 'c_tan': c_tan}
    
    return ct, cp, np.rad2deg(theta), d_alpha, fn, ft, mp, data

# Stand-alone run (same driver as actuator_cylinder_3D.py): lab-scale X-Rotor-like data (same values as the WES 2025 rotor:
# 2 blades, lambda = 4, c = 0.075 m, D = 1.5 m, U_inf = 4 m/s). The inputs are ignored by the test driver above.
# NOTE: needs 'polars/NACA0021_Re1p5e7n6.xls' relative to the working directory (not in the repository).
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
    a, b, __, __, __, __, __, __ = actuator_cylinder(blades, tsr, c_r, 0, polar, n_elements)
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