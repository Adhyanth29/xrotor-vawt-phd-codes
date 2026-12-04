# actuator_cylinder_x.py - 2D actuator-cylinder (AC) solver for ONE horizontal slice of a VAWT (X-Rotor version).
#
# Implements the 2D actuator cylinder of Madsen (1982) with the linearised solution (Madsen et al. 2014,
# Cheng et al. 2016) and the 'modified linear' correction k_a = 1/(1-a) of Madsen et al. (2014, as in HAWC2).
# Adapted by the author from the 2D AC codes of Bruce LeBlanc and Carlos Simao Ferreira
# (../Bruce codes/AC Code/actuator-cylinder/Actuator_Cylinder.py, ../Carlos AC Code/Calculations/Actuator_Cylinder.py).
# X-Rotor-specific additions: blade cone angle (ang_norm) to project the normal velocity / loads of a coned blade
# onto the horizontal slice, a Prandtl tip-loss factor (tip_correction) applied to the induced velocities, and a
# per-azimuth pitch offset added to the angle of attack before the polar look-up (polar_pitch).
# Implements the 2DAC method described in WES 2024 (Giri Ajay et al., 'Aerodynamic model comparison for an X-shaped
# VAWT', doi:10.5194/wes-9-453-2024, Sect. 2.1.2). Not used for the published WES 2024 results (those used the ferreira-ac code, i.e. '../Carlos AC Code/Calculations'; confirmed by the author).
# (The workbooks read by that paper's benchmark_data_storage.m are named 'case_XRotor_Uinf_12_tsr_40._pitch_0.xls', i.e. the
# np.array2string naming and test matrix of '../Carlos AC Code/Calculations/Scritp_calculate_solutions_Primary_Rotor.ipynb';
# x_rotor_main.py in this folder is set up for the lab-scale rotor.) The XROTOR H2020 deliverables (D2.3/D2.4/D2.6) also
# report actuator-cylinder results; which code version produced those is not documented here.
#
# Non-dimensional frame used inside actuator_cylinder(): radius R = 1, U_inf = 1, rho kept (default 1.225), so
# chord = c/R, omega = lambda_local, and blade forces come out per unit blade span in units of U_inf^2*R
# (multiply by U_inf^2*R to get N/m, see vawt_engine.model()).
# Coordinates of the slice: x streamwise (wind along +x), y lateral; blade/control point at
# x = -R sin(theta), y = R cos(theta); theta = 0 at +y where the blade moves into the wind with the chord parallel
# to it; theta in (0, 180) deg = upwind half (x < 0), (180, 360) deg = downwind half. Rotation counter-clockwise
# seen from above. Unit vectors: e_t = (cos theta, sin theta) (along the relative flow from rotation, leading edge
# -> trailing edge), e_n = (sin theta, -cos theta) (pointing inwards, towards the rotor axis).
#
# Functions: points() (control points + influence matrices), dynamic_stall() (Beddoes-Leishman, optional, off by
# default), actuator_cylinder() (iterative AC solution). The __main__ block is a stand-alone test for a
# lab-scale geometry (see NOTE there).
# Dependencies: numpy, pandas, matplotlib. NOTE: np.trapz is used, which no longer exists in recent NumPy
# (2.x); run with NumPy < 2 or an environment where np.trapz is available.
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
plt.style.use('ggplot')
import os

# points(n, f, r): discretise the actuator cylinder and build the influence matrices of the linear solution.
# Inputs : n [-] number of azimuthal elements/control points (int, even); f [-] radial factor of the evaluation
#          points (f > 1 just outside the cylinder, f < 1 just inside); r [-] cylinder radius (1 in this code).
# Outputs: theta (n,) [rad] element-centre azimuths; mat_x, mat_y (n, n) [-] influence coefficients, element
#          [i][j] = integral over the panel centred on theta[i] of the x- / y-kernel evaluated at point j.
#          The x-induced velocity at the evaluation points is then wx = -1/(2 pi) * mat_x . qn (see actuator_cylinder).
def points(n, f, r):
    #To define the control points (discretising theta)
    # Element width and element-centre azimuths theta_i = (i + 1/2)*d_theta, i = 0..n-1 [rad];
    # control points on the cylinder: x = -r sin(theta), y = r cos(theta) (wind along +x).
    d_theta = 2*np.pi/n
    theta = np.arange(d_theta/2, 2*np.pi, d_theta)      #arange = start, stop, step
    x = -r*np.sin(theta)  # control point x [-]
    y = r*np.cos(theta)  # control point y [-]
    
    # Evaluation points (xe, ye) [-] where the induced velocity is computed: control points moved radially by f.
    xe = f*x
    ye = f*y
    #This is to avoid singularity issues at the cylinder boundaries
    
    #Now to find the influence coefficients/matrices
    # Influence matrices (n x n): row i = source panel around theta[i], column j = evaluation point j.
    mat_x = np.zeros([n, n])
    mat_y = np.zeros([n, n])
    
    #The following section could be vectorised to make the code run super fast ---- to do - Adhyanth
    for i in np.arange(n):
        # t: 1000 integration points [rad] spanning the panel theta[i] +/- d_theta/2 (trapezoidal quadrature).
        t = np.linspace(theta[i] - 0.5*d_theta, theta[i] + 0.5*d_theta, 1000)
        for j in np.arange(n):
            # Kernels of the linear AC solution (Madsen 1982; Madsen et al. 2014) for a unit normal load on the panel:
            #   mx = -[ (x + sin t) sin t - (y - cos t) cos t ] / [ (x + sin t)^2 + (y - cos t)^2 ]
            #   my = -[ (x + sin t) cos t + (y - cos t) sin t ] / [ (x + sin t)^2 + (y - cos t)^2 ]
            # with (x, y) = (xe[j], ye[j]). Combined with the -1/(2 pi) factor in actuator_cylinder() this gives
            #   w_x = 1/(2 pi) * int Q_n(t) [ (x + sin t) sin t - (y - cos t) cos t ] / [...] dt
            #   w_y = 1/(2 pi) * int Q_n(t) [ (x + sin t) cos t + (y - cos t) sin t ] / [...] dt
            # (only the normal loading Q_n is retained, as in the linear solution; the extra wake/inside terms are added
            # separately in actuator_cylinder()).
            mx = (-(xe[j] + np.sin(t))*np.sin(t) + (ye[j] - np.cos(t))*np.cos(t))/((xe[j] + np.sin(t))**2 + (ye[j] - np.cos(t))**2)
            my = (-(xe[j] + np.sin(t))*np.cos(t) - (ye[j] - np.cos(t))*np.sin(t))/((xe[j] + np.sin(t))**2 + (ye[j] - np.cos(t))**2)
            
            mat_x[i][j] = np.trapz(mx, t)  # panel integral (trapezoidal rule)
            mat_y[i][j] = np.trapz(my, t)
            #end of loop
    #end of loop
    return theta, mat_x, mat_y

    
# def calc_integrand_matrix(theta, d_theta, xe, ye, n):
#     #This is to calculate the matrices inside the integrand for the induced velocities in x and y'

    
#     for i in range (1,n+1):
#         t = np.linspace(theta[i] - 0.5*d_theta, theta[i] + 0.5*d_theta, 1000)
#         for j in range (1,n+1):
#             mx = (-(xe[j] + np.sin(t))*np.sin(t) + (ye[j] - np.cos(theta))*np.cos(theta))/((xe[j] + np.sin(t))**2 + (ye[j] - np.cos(t))**2)
#             my = (-(xe[j] + np.sin(t))*np.cos(t) - (ye[j] - np.cos(theta))*np.sin(theta))/((xe[j] + np.sin(t))**2 + (ye[j] - np.cos(t))**2)
            
#             mat_x[i][j] = np.trapz(mx, t)
#             mat_y[i][j] = np.trapz(my, t)
#     return mat_x, mat_y
    
# dynamic_stall(alpha, time, chord, u_rel, polar, constants): Beddoes-Leishman dynamic-stall model (copied from
# the reference AC codes). Only used when actuator_cylinder(..., ds_flag=1); the driver stored here (x_rotor_main.py) is
# run WITHOUT dynamic stall (ds_flag = 0).
# Inputs : alpha (n,) [rad] quasi-steady angle of attack over one revolution; time (n,) time of each azimuth
#          (theta/omega, non-dimensional in the AC frame); chord [-] c/R; u_rel (n,) relative velocity [-];
#          polar: DataFrame with columns alpha [deg], cl, cd; constants: dict with Tp, Tf, Tv, Tvl (time
#          constants in semi-chords).
# Outputs: cl, cd (n,) [-] unsteady coefficients of the last of n_iter repeated revolutions (periodic state).
# NOTE: the speed of sound a = 343 m/s set below is overwritten by the loop variable of 'for i, a in enumerate(alpha_st)'
# (cn-limit loop), so Ka*chord/a in the impulsive terms uses the last polar angle [rad] instead of 343 m/s - exactly as in the other copies of this routine (Bruce/Carlos 2D AC, 3D AC files). No effect while ds_flag = 0.
def dynamic_stall(alpha, time, chord, u_rel, polar, constants):
    # Calculates dynamic stall using the Beddoes-Leishman Approach
    # Inputs
    # offset = 1.38 # degrees offset
    offset = 0  # degrees offset

    a = 343         # Speed of sound [m/s]
    n_iter = 10     # number of iterations
    n_el = len(alpha)  # number of elements (azimuths) in one revolution

    # Define cyclic blade pitching oscillations
    dt = time[1] - time[0]      # Time Step
    ds = u_rel * dt / (chord/2)  # relative distance traveled by airfoil in semi-chords

    #extend to size for iterations
    # Repeat the revolution n_iter times so that the lagged states become periodic; only the last revolution is returned.
    alpha = np.tile(alpha, [1, n_iter])[0]
    time = np.tile(time, [1, n_iter])[0]
    u_rel = np.tile(u_rel, [1, n_iter])[0]
    ds = np.tile(ds, [1, n_iter])[0]

    # constants given directly from Beddoes model
    # Circulatory indicial (step-response) function, two-term exponential approximation with Beddoes' constants:
    # phi(s) = 1 - A1 exp(-b1 s) - A2 exp(-b2 s), s = distance travelled in semi-chords.
    A1 = 0.3
    A2 = 0.7
    b1 = 0.14
    b2 = 0.53
    # constants from leishman book (principles of helicopter aerodynamics)
    # A1 = 0.918
    # A2 = 0.082
    # b1 = 0.366
    # b2 = 0.102

    eta = 0.95      # recovery factor
    # Ka: impulsive (non-circulatory) time-constant factor, T_I = Ka * c / a.
    Ka = 0.75

    # Set constants from input variable
    Tp = constants['Tp']
    Tf = constants['Tf']
    Tv = constants['Tv']
    Tvl = constants['Tvl']

    # Polar
    # Static polar in radians; normal/chordwise force coefficients from lift and drag:
    #   cn = cl cos(alpha) + cd sin(alpha),  cc = cl sin(alpha) - cd cos(alpha).
    alpha_st = np.deg2rad(polar.alpha + offset)
    cl_st = polar.cl  # static lift coefficient
    cd_st = polar.cd  # static drag coefficient
    cn_st = cl_st * np.cos(alpha_st) + cd_st * np.sin(alpha_st)  # static normal-force coefficient
    cc_st = cl_st * np.sin(alpha_st) - cd_st * np.cos(alpha_st)  # static chordwise-force coefficient

    # find linear range of airfoil between -5 and 5 degrees aoa
    # Indices of the static polar within -5..5 deg (assumed linear-lift range).
    a_range = np.where(((alpha_st >= np.deg2rad(-5)) & (alpha_st <= np.deg2rad(5))))

    # calculate zero lift aoa, and lift slope of linear region
    # alpha_0: zero-lift angle [rad]; cl_0, cd_0, cn_0: coefficients at alpha = 0; cl_a: lift slope [1/rad].
    alpha_0 = np.interp(0, cl_st[a_range[0]], alpha_st[a_range[0]])
    cl_0 = np.interp(0, alpha_st[a_range[0]], cl_st[a_range[0]])
    cd_0 = np.interp(0, alpha_st[a_range[0]], cd_st[a_range[0]])
    cl_a = np.max(cl_st / (alpha_st - alpha_0))

    cn_0 = np.interp(0, alpha_st[a_range[0]], cn_st[a_range[0]])

    # cn_a: normal-force slope [1/rad] (max of cn/(alpha - alpha_0) over the linear range).
    # Maximal normal force curve slope
    cn_a = np.max(cn_st / (alpha_st[a_range[0]] - alpha_0))

    # CN limit for vortex shedding
    cn_slope = np.gradient(cn_st, alpha_st)

    # Critical normal-force coefficients for leading-edge vortex shedding: 0.9 * cn at the first point where
    # d(cn)/d(alpha) <= 0 within 0..-15 deg (cn_lim_neg) and 0..15 deg (cn_lim_pos); default -1.5 / +1.5.
    # NOTE: flag_pos is never cleared (both branches reset flag_neg), so cn_lim_pos is always overwritten with 1.5
    # below; kept as written (dynamic stall is off by default).
    flag_neg = 1
    flag_pos = 1
    for i, a in enumerate(alpha_st):
        if 'cn_lim_neg' in locals():
            flag_neg = 0
            pass
        elif (a >= np.deg2rad(-15)) & (a <= 0):
            if cn_slope[i] <= 0:
                cn_lim_neg = 0.9 * cn_st[i]
                flag_neg = 0
        if 'cn_lim_pos' in locals():
            flag_neg = 0
            pass
        elif (a > 0) & (a <= np.deg2rad(15)):
            if cn_slope[i] <= 0:
                cn_lim_pos = 0.9 * cn_st[i]
                flag_neg = 0
    
    #Finally setting Cn limits
    if (flag_neg):
        cn_lim_neg = -1.5
    if (flag_pos):
        cn_lim_pos = 1.5
    

    # theoretical separation location corrected for NANs
    # Static trailing-edge separation point from Kirchhoff flow: cn = cn_a (alpha - alpha_0) ((1 + sqrt f)/2)^2
    #   -> f = ( 2 sqrt( cn / (cn_a (alpha - alpha_0)) ) - 1 )^2 ; NaN (e.g. alpha = alpha_0) replaced by 1 (attached).
    f_st = (2 * np.sqrt(cn_st / (cn_a * (alpha_st - alpha_0))) - 1)**2
    f_st[np.isnan(f_st)] = 1  # f = 1 -> fully attached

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


    # Dynamic Model

    # Time marching of the Beddoes-Leishman states (Leishman & Beddoes 1989): attached flow -> separated flow -> vortex.
    for n in range(1, length):
        # d_alpha[n] = alpha[n] - alpha[n-1]
        # NOTE: increment defined as alpha[n-1] - alpha[n] (the commented line above has the usual alpha[n] - alpha[n-1]).
        d_alpha[n] = alpha[n-1] - alpha[n]
        ##### Module 1 - Attached flow: circulatory terms, impulsive terms due to angle of attack and pitch rate

        # circulatory
        # Deficiency functions (recursive Duhamel integral): X_n = X_{n-1} e^{-b1 ds} + A1 d_alpha e^{-b1 ds/2}, same for Y
        # with A2, b2; effective angle alpha_e = alpha - X - Y; circulatory normal force cn_c = cn_a (alpha_e - alpha_0).
        x[n] = x[n - 1] * np.exp(-b1 * ds[n]) + A1 * d_alpha[n] * np.exp(-b1 * ds[n] / 2)
        y[n] = y[n - 1] * np.exp(-b2 * ds[n]) + A2 * d_alpha[n] * np.exp(-b2 * ds[n] / 2)
        alpha_e[n] = alpha[n] - x[n] - y[n]  # effective angle of attack [rad]
        cn_c[n] = cn_a * (alpha_e[n] - alpha_0)  # circulatory normal force

        # Impulsive
        # Non-circulatory (impulsive) normal force: D_n = D_{n-1} e^{-dt/(Ka c/a)} + (d_alpha_n - d_alpha_{n-1})/dt e^{-dt/(2 Ka c/a)},
        # cn_i = 3 c / u_rel * (d_alpha/dt - D).
        d[n] = d[n - 1] * np.exp(-dt / (Ka * chord/a)) + \
               (d_alpha[n] - d_alpha[n - 1]) / dt * np.exp(-dt / (2 * Ka * chord / a))
        cn_i[n] = 3 * chord / u_rel[n] * (d_alpha[n] / dt - d[n])  # impulsive normal force

        # Forces in attached flow
        cn_attached[n] = cn_c[n] + cn_i[n]  # attached-flow normal force
        cc_attached[n] = cn_a * (alpha_e[n] - alpha_0)**2  # attached-flow chordwise force

        ##### Module 2 - Separated flow: leading and trailing edge pressure response

        # Leading edge pressure response
        # Leading-edge pressure lag (time constant Tp): cn' = cn_attached - Dp; equivalent angle alpha_p = (cn' - cn_0)/cn_a;
        # separation point f_p from the static f(alpha) curve.
        dp[n] = dp[n - 1] * np.exp(-ds[n] / Tp) + (cn_attached[n] - cn_attached[n - 1]) * np.exp(-ds[n] / (2 * Tp))
        cn_prime[n] = cn_attached[n] - dp[n]
        alpha_p[n] = (cn_prime[n] - cn_0) / cn_a
        f_p[n] = np.interp(alpha_p[n], alpha_st, f_st)

        # Trailing edge pressure response
        # Boundary-layer lag on the separation point (time constant Tf): f' = f_p - Df.
        df[n] = df[n - 1] * np.exp(-ds[n] / Tf) + (f_p[n] - f_p[n - 1]) * np.exp(-ds[n] / (2 * Tf))
        f_prime[n] = f_p[n] - df[n]

        # Forces in separated flow
        # Separated-flow forces (Kirchhoff): cn_s = cn_a ((1 + sqrt f')/2)^2 alpha_e + cn_i ; cc_s = eta cn_a (alpha_e - alpha_0)^2 sqrt f'.
        cn_separated[n] = cn_a * ((1 + np.sqrt(f_prime[n]))/2)**2 * alpha_e[n] + cn_i[n]
        cc_separated[n] = eta * cn_a * (alpha_e[n] - alpha_0)**2 * np.sqrt(f_prime[n])

        ##### Module 3 - Vortex shedding
        # Criteria for dynamic stall vortex shedding

        # Time variable
        # Non-dimensional vortex time tau_v (semi-chords travelled, vortex convection speed 0.45 u_rel) runs while |cn'|
        # exceeds the critical value, otherwise reset to 0.
        if (cn_prime[n] > cn_lim_pos) | (cn_prime[n] < cn_lim_neg):
            tau_v[n] = tau_v[n-1] + dt / (chord/2) * u_rel[n] * 0.45
        else:
            tau_v[n] = 0

        # Vortex normal force coefficient
        # Vortex lift increment: cv = cn_c (1 - K_n), K_n = (1 + sqrt f')^2 / 4; accumulated with decay constant Tv while
        # tau_v < Tvl (vortex over the chord) and |cv| exceeds |cn| of the previous step, otherwise it only decays.
        kn[n] = (1 + np.sqrt(f_prime[n]))**2 / 4
        cv[n] = cn_c[n] * (1 - kn[n])

        # Accumulated vortex normal force due to leading edge separation
        if ((tau_v[n] < Tvl) & (np.abs(cv[n]) - np.abs(cn[n-1]) > 0)):
            cn_vortex[n] = cn_vortex[n - 1] * np.exp(-ds[n] / Tv) + (cv[n] - cv[n - 1]) * np.exp(-ds[n] / (2 * Tv))
        else:
            cn_vortex[n] = cn_vortex[n - 1] * np.exp(-ds[n] / Tv)

        # Module 4 : Final force
        # Total coefficients, back to lift/drag axes: cl = cn cos(alpha) + cc sin(alpha); cd = cn sin(alpha) - cc cos(alpha) + cd_0.
        cn[n] = cn_vortex[n] + cn_separated[n]
        cc[n] = cc_separated[n]
        cl[n] = cn[n] * np.cos(alpha[n]) + cc[n] * np.sin(alpha[n])
        cd[n] = cn[n] * np.sin(alpha[n]) - cc[n] * np.cos(alpha[n]) + cd_0
    # Select last iteration
    cl_final = cl[-n_el:]  # last revolution only
    cd_final = cd[-n_el:]
    cc_final = cc[-n_el:]
    return cl_final, cd_final #, cc_final    # Return new CL and CD
    
#Actuator Cylinder calculation
# actuator_cylinder(b, tsr, c_r, ang_norm, polar, polar_pitch, theta_p, n, tip_correction, rho=1.225, ds_flag=0)
# Solves one 2D AC slice iteratively for the induced velocities (Madsen linear solution with modified-linear
# correction) and returns loads and performance of the slice.
# Inputs:
#   b              [-]    number of blades
#   tsr            [-]    LOCAL tip-speed ratio of the slice, omega*r_local/U_inf (vawt_engine passes tsr_local)
#   c_r            [-]    chord-to-local-radius ratio c/r of the blade element in this slice
#   ang_norm       [rad]  angle between the blade element and the vertical (cone angle; 'angle_to_normal' in
#                         vawt_engine, = atan(dr/dz)); 0 for a straight (H) blade
#   polar          DataFrame with columns alpha [deg], cl, cd, cm (from polars/create_polar.ipynb)
#   polar_pitch    [deg]  pitch offset added to the angle of attack before the polar look-up; scalar or (n,).
#                         Sign: alpha > 0 when the relative flow has an inward component (upwind half), so a
#                         positive polar_pitch raises the upwind and lowers the downwind angle of attack, i.e.
#                         it corresponds to the leading edge pitched TOWARDS the rotation axis (positive beta
#                         of WES 2024)
#   theta_p        [rad]  geometric pitch used in the force rotation - NOTE: overwritten with 0 below, so it has
#                         no effect; pitch enters only through polar_pitch
#   n              [-]    number of azimuthal elements (72 -> 5 deg, as in WES 2024)
#   tip_correction [-]    Prandtl tip-loss factor F of this slice (from vawt_engine.PrandtlTipRootCorrection);
#                         induced velocities are divided by F
#   rho            [kg/m^3] air density; ds_flag: 1 = Beddoes-Leishman dynamic stall, 0 = static polar
# Outputs (tuple): ct [-] slice thrust coefficient (based on 2R per unit height); cp [-] slice power coefficient;
#   theta (n,) [deg] element azimuths; d_alpha (n,) [deg] angle of attack incl. polar_pitch;
#   fn, ft (n,) blade normal / tangential force per unit blade span in the R = U_inf = 1 frame (rho included;
#   multiply by U_inf^2*R to get N/m); mp (n,) pitching moment per unit span (times U_inf^2*R^2 -> Nm/m);
#   data: dict with ct, cp, theta, alpha, c_norm, c_tan, cl, cd, v_rel, wn, wt (all per azimuth, non-dimensional).
# ct, cp are NaN if the iteration did not converge within max_iter.
def actuator_cylinder(b, tsr, c_r, ang_norm, polar, polar_pitch, theta_p, n, tip_correction, rho = 1.225, ds_flag = 0):

    # Non-dimensional frame: R = 1, U_inf = 1; chord = c/R; omega = lambda (rotational speed in units of U_inf/R).
    r = 1 #normalised radius
    u_inf = 1  # freestream speed [-] (normalised)
    chord = r*c_r  # chord c/R [-]
    omega = tsr*u_inf/r  # rotational speed in units of U_inf/R, = local tip-speed ratio
    vx = 0
    vy = 0
    vt = 0
    vn = 0
    v_rel = 0
    # Placeholders for alpha / angle of attack (overwritten inside the iteration).
    alpha = np.ones(n)
    d_alpha = 0
    theta_p = 0  # NOTE: overrides the theta_p argument; pitch acts only via polar_pitch
    # relax: under-relaxation weight of the previous iterate (w_new = (1 - relax) w + relax w_old).
    relax = 0.5 

    #Azimuthal angle and integrand matrices
    theta = 1
    mat_x = 1
    mat_y = 1

    #Loop conditions
    # Convergence: max |change| of the induced velocities per iteration < tol, at most max_iter iterations.
    tol = 1e-6
    dx = np.ones(n)  # change of wx per control point (convergence measure)
    dy = np.ones(n)  # change of wy per control point
    max_iter = 1000  # maximum number of iterations
    iter = 0

    #Initiating variables
    # wx, wy (n,) [-]: induced velocities at the control points normalised by U_inf (x streamwise, y lateral);
    # wx_o, wy_o: values of the previous iteration.
    wx = np.zeros(n)
    wy = np.zeros(n)
    wx_o = np.zeros(n)
    wy_o = np.zeros(n)
    fn = 0.0
    ft = 0.0
    ct = 0.0
    ka = 0.0
    c_norm = 0.0
    c_tan = 0.0
    cl = 0.0
    cd = 0.0
    v_rel = 0.0
    

    # f = 1.001: evaluation points just OUTSIDE the cylinder (region 3 of Madsen for the downwind half).
    f = 1.001         #evaluation factor for point (to avoid singularity issues for at the edge of the AC)
    
    #obtaining discretized theta, and integrand matriced for the induced velocity
    theta, mat_x, mat_y = points(n, f, r)  # theta (n,) [rad], influence matrices (n, n)
    # Non-dimensional time at each azimuth (only used by the dynamic-stall model).
    time = theta/omega
    
    #Dynamic Stall constants (from Beddoes-Leishman model)
    Tp = .8      # peak pressure - cn lag (number from delphine, replace with 0.8)
    Tf = 5         # Boundary layer = peak pressure lag (replace with 5)
    Tv = 5         # vortex decay constant (replace with 5)
    Tvl = 5        # trailing edge position, in semichords (replace with 5), or calculate better
    consts = {'Tp': Tp, 'Tf': Tf, 'Tv': Tv, 'Tvl': Tvl}  # time constants for dynamic_stall()

    # Fixed-point iteration on the induced velocity field.
    while(np.any(dx>tol) or np.any(dy>tol)) and (iter < max_iter):
        #loop to iterate the induced velocites
        
        #velocites in cartesian
        vx = u_inf + u_inf*wx   #Velocity in X = ambient + induced
        vy = u_inf*wy           #Velocity in Y = ambient (0) + induced
        
        #Tangential and Normal velocities
        # Velocity components in the blade frame (per unit U_inf):
        #   V_t = Vx cos(theta) + Vy sin(theta) + omega r          (along e_t, rotation contribution omega r)
        #   V_n = (Vx sin(theta) - Vy cos(theta)) cos(ang_norm)    (along e_n, inwards; for a coned blade only the
        #         component normal to the inclined blade element is retained -> factor cos(cone angle))
        vt = vx*np.cos(theta) + vy*np.sin(theta) + omega*r       #Tangential
        vn = (vx*np.sin(theta) - vy*np.cos(theta))*np.cos(ang_norm)    #Normal (acts inwards and perpendicular to axis of the rotor)

        # Relative velocity magnitude W = sqrt(V_t^2 + V_n^2) [-].
        v_rel = np.sqrt(vt**2 + vn**2)


        #pitch of blade
        # Angle of attack alpha = atan(V_n / V_t) - theta_p [rad] (theta_p = 0 here); d_alpha [deg] = alpha + polar_pitch,
        # i.e. a fixed pitch offset is applied by shifting the look-up angle in the polar.
        alpha = np.arctan(vn/vt) - theta_p
        d_alpha = np.rad2deg(alpha) + polar_pitch  # angle of attack used in the polar look-up [deg]
        
        #Finding normal and tangential loads via interpolation
        # Lift/drag coefficients from the static polar (linear interpolation in alpha [deg]) or from dynamic stall.
        # NOTE: dynamic_stall() is given alpha (without polar_pitch), so with ds_flag = 1 the pitch offset does not enter
        # cl and cd (cm below still uses d_alpha).
        if ds_flag == 1:
            cl, cd = dynamic_stall(alpha, time, chord, v_rel, polar, consts) 
        else:
            cl = np.interp(d_alpha, polar.alpha, polar.cl)
            cd = np.interp(d_alpha, polar.alpha, polar.cd)
        cm = np.interp(d_alpha, polar.alpha, polar.cm)  # moment coefficient (always from the static polar)

        # Lift and drag per unit blade span: L = 0.5 rho W^2 c cl, D = 0.5 rho W^2 c cd (non-dimensional frame).
        lift = 1/2*rho*v_rel**2*chord*cl
        drag = 1/2*rho*v_rel**2*chord*cd  # drag per unit span
        
        #tangential and normal forces are obtained from the component diagram using pitch angle
        
        # Blade force coefficients and forces per unit span (sign convention):
        #   c_tan = cl sin(alpha) - cd cos(alpha),  c_norm = cl cos(alpha) + cd sin(alpha)
        #   ft = L sin(alpha) - D cos(alpha)  > 0 in the direction of blade motion (torque producing)
        #   fn = L cos(alpha) + D sin(alpha)  > 0 along e_n, i.e. force on the blade pointing towards the rotor axis
        #   mp = 0.5 rho W^2 c^2 cm           pitching moment per unit span
        c_tan = cl*np.sin(alpha) - cd*np.cos(alpha)
        c_norm = cl*np.cos(alpha) + cd*np.sin(alpha)
        
        ft = lift*np.sin(alpha) - drag*np.cos(alpha)
        fn = (lift*np.cos(alpha) + drag*np.sin(alpha))
        mp = 0.5 * rho * v_rel ** 2 * chord**2 * cm  # pitching moment per unit span

        #from here forces need to be calculated to find loading on each element as q (volume force)

        # AC loading (volume force per unit arc length of the cylinder, normalised by rho U_inf^2), Madsen's Q_n, Q_t:
        #   Q_t = -B (fn sin(theta_p) + ft cos(theta_p)) / (2 pi rho U_inf^2 R) / cos(cone)
        #   Q_n =  B (fn cos(theta_p) - ft sin(theta_p)) / (2 pi rho U_inf^2 R)
        # The blade loads are spread uniformly over the circumference (B blades over 2 pi R). The 1/cos(cone) on Q_t converts
        # the load per unit blade span into load per unit slice height (dz = ds cos(cone)); for Q_n the projection of fn
        # onto the horizontal plane (cos) and the same span-to-height conversion (1/cos) cancel.
        qt = -b*(fn*np.sin(theta_p) + ft*np.cos(theta_p))/(2*np.pi*rho*u_inf**2*r)/np.cos(ang_norm)
        qn = b*(fn*np.cos(theta_p) - ft*np.sin(theta_p))/(2*np.pi*rho*u_inf**2*r)

        #Thrust coeff
        # Slice thrust coefficient (Madsen): C_T = int_0^{2 pi} ( Q_n sin(theta) + Q_t cos(theta) ) d theta  (based on 2R per
        # unit height). Modified linear solution (Madsen et al. 2014, HAWC2): equivalent induction
        #   a = 0.0892 C_T^3 + 0.0544 C_T^2 + 0.2511 C_T - 0.0017,  correction factor k_a = 1 / (1 - a).
        ct = np.trapz(qn*np.sin(theta) + qt*np.cos(theta), theta)
        a = 0.0892*ct**3 + 0.0544*ct**2 + 0.2511*ct - 0.0017   #uses both Ct=4a(1-a) as well as the glauert correction for a>0.3
                                                               # was implemented in the HAWC2 code
        ka = np.abs(1/(1-a))  # modified-linear correction factor k_a [-]

        #To find induced velocities on the overall flowfield(wx would be updated with effect of cylinder regions)
        # Linear-solution induced velocities at the evaluation points from the normal loading (mat_x is symmetric, so the
        # product order does not matter; mat_y is not, and qn . mat_y sums over the source panels):
        #   w_x = -1/(2 pi) mat_x Q_n ,  w_y = -1/(2 pi) Q_n mat_y
        wx = -1/(2*np.pi) * np.matmul(mat_x,qn)  # x-induced velocity at the evaluation points [-]
        wy = -1/(2*np.pi) * np.matmul(qn,mat_y)  # y-induced velocity at the evaluation points [-]

        
        #induced velocity due to cylinder (the two additional source terms)
        #f>1 = Region 3
        #f<1 = Region 2 (upwind and downwind cycles have different equations)

        # Extra terms of the linear solution (Madsen 1982; Madsen et al. 2014; Cheng et al. 2016): a point inside the
        # cylinder feels -Q_n of the upwind cylinder point at the same y; a point in the wake behind the cylinder (f > 1,
        # downwind half) feels in addition +Q_n of the downwind cylinder point at the same y:
        #   w_x += Q_n(theta_j) - Q_n(2 pi - theta_j),  j in the downwind half.
        # Only the f > 1 branch is used (f = 1.001).
        # NOTE on the index: with theta_i = (i + 1/2) d_theta the panel at the same y on the upwind side is i = n-1-j
        # (theta_{n-1-j} = 2 pi - theta_j), which is what the reference codes of B. LeBlanc and C. Simao Ferreira use.
        # Here n-j is used, i.e. the upwind panel one step (d_theta) closer to theta = 180 deg, and for j = n/2 the term
        # cancels (qn[j] - qn[j]). Kept as written; it only alters the downwind-half induction term (expected to be a small effect
        # at n = 72, not quantified here). It does not affect the WES 2024 results, which used the ferreira-ac code (author-confirmed).
        if f>1:
            for j in np.arange(int(n/2), n):
                wx[j] = wx[j] + qn[j] - qn[n - j]  # NOTE: mirror index n-j; the same-y upwind panel is n-1-j (see above)
        elif f<1:
            for j in np.arange(0,int(n/2)):
                wx[j] = wx[j] + qn[j]  # inside the cylinder, upwind half (unused branch); NOTE: + sign here, Madsen / reference codes have -qn[j]
            for j in np.arange(int(n/2), n):
                wx[j] = wx[j] - qn[n - j]  # inside the cylinder, downwind half (unused branch); NOTE: same n-j index

        # Modified-linear correction and Prandtl tip loss: w = k_a w / F.
        wx = ka*wx/tip_correction
        wy = ka*wy/tip_correction
        
        #Relaxation factor
        # Under-relaxation with the previous iterate.
        wx = ((1 - relax) * wx + relax * wx_o)
        wy = ((1 - relax) * wy + relax * wy_o)
        
        # Convergence check (absolute change per control point).
        dx = abs(wx - wx_o)
        dy = abs(wy - wy_o)
        wx_o = wx
        wy_o = wy
        iter += 1
        #print(iter)
        #End While
    # Induced velocity rotated into the blade frame: w_t = wx cos(theta) + wy sin(theta), w_n = wx sin(theta) - wy cos(theta).
    wt = wx*np.cos(theta) + wy*np.sin(theta)     #Tangential induced velocity 
    wn = wx*np.sin(theta) - wy*np.cos(theta)  # normal induced velocity (inwards) [-]
    
    if iter < max_iter: # means it has converged
        # Slice power coefficient (time-averaged over one revolution):
        #   C_P = 1/(2 pi) int_0^{2 pi} B (ft cos(theta_p) + fn sin(theta_p)) omega R / (0.5 rho (2R) U_inf^3) / cos(cone) d theta
        # (1/cos(cone): tangential load per unit blade span -> per unit slice height, as for Q_t).
        temp = b * ((ft * np.cos(theta_p) + fn * np.sin(theta_p)) * omega * r) / (0.5 * rho * 2 * r * u_inf**3)/np.cos(ang_norm) 
        cp = 1 / (2 * np.pi) * np.trapz(temp, theta)  # slice power coefficient [-]
        print('ct ',ct)
    else:
        print('dx', max(dx))
        print('dy', max(dy))
        print('ct ',ct)
        cp = np.nan   # not converged -> NaN
        ct = np.nan

     #Normal induced velocity
    # Per-azimuth diagnostics (non-dimensional); theta converted to degrees.
    data = {'ct': ct, 'cp': cp, 'theta': np.rad2deg(theta), 'alpha': d_alpha, 'c_norm': c_norm,'cl': cl, 'cd': cd, 'v_rel': v_rel, 'c_tan': c_tan, 'wn': wn, 'wt': wt}
    
    return ct, cp, np.rad2deg(theta), d_alpha, fn, ft, mp, data  # theta returned in degrees

# Stand-alone test: one slice with lab-scale parameters (D = 1.5 m, c = 0.075 m, lambda = 4, U_inf = 4 m/s,
# 2 blades, 30 deg cone angle via ang_norm = 0.523 rad) using the NACA0021 polar at Re 1.5e7 from polars/.
# NOTE: actuator_cylinder() returns a tuple, so data['ct'] and the data[...] plots below raise a TypeError as
# written; use the 8th returned element (the dict) instead. Kept unchanged.
if __name__ == '__main__':
    blades = 2  # number of blades
    tsr = 4  # tip-speed ratio
    chord = .075  # chord [m] (lab-scale X-Rotor, WES 2025)
    diameter = 1.5  # rotor diameter [m]
    height = 1.5
    radius = diameter/2
    c_r = chord / radius  # chord-to-radius ratio [-]
    # c_r = 0.14
    n_elements = 36  # azimuthal elements (10 deg)
    # theta_1 = np.linspace(0,2*np.pi,n_elements)
    # pitch = np.deg2rad(10) * np.sin(theta_1 + np.pi/2)
    pitch = np.deg2rad(0)
    # Read in a polar
    cd = os.getcwd()

    u_inf = 4  # freestream [m/s] (not used by the solver, which is non-dimensional)

    # DSFlag: dynamic stall flag (not passed on to actuator_cylinder below).
    DSFlag = 0            # Dynamic Stall Flag

    # polarname = 'NACA_0021_T1_Re0.100_M0.00_N9.0_360_M.dat'
    filename = 'polars/' + 'NACA0021_Re1p5e7n6.xls'
    #polars = pd.read_csv(filename)
    polar = (pd.read_excel(filename))  # polar table: columns alpha [deg], cl, cd, cm

    # Positional arguments: b, tsr, c_r, ang_norm = 0.523 rad (30 deg), polar, polar_pitch = 0, theta_p = 0, n,
    # tip_correction = 1 (no tip loss).
    data = actuator_cylinder(blades, tsr, c_r, 0.523, polar, 0, 0, n_elements, 1)
    #b, tsr, c_r, ang_norm, polar, polar_pitch, theta_p, n, tip_correction, rho = 1.225, ds_flag = 0):
    #blades, tsr_local[i], c_r,ang_normal, polarlocal,polar_angle_pitch[i,:],0, n_el,tip_correction,rho, ds_flag
    print('CT: '.format(data['ct']))  # NOTE: format string has no {} placeholder, prints only 'CT: '
    # data['fn'] = data['fn'].copy() * radius
    # data['ft'] = data['ft'].copy() * radius

    plt.figure()
    plt.plot(data['theta'], data['alpha'])
    plt.title('Angle of Attack for TSR: {} '.format(tsr))
    plt.xlabel('Azimuth (deg)')
    plt.ylabel('Alpha (deg)')

    plt.figure()
    plt.plot(data['theta'], data['c_norm'], label='Cn')
    plt.plot(data['theta'], data['c_tan'], label='Ctan')
    plt.title('Blade loading for TSR: ' + str(tsr))
    plt.xlabel('Azimuth (deg)')
    plt.ylabel('Cn and Ct')
    plt.legend()

    # plt.figure()
    # plt.plot(data['theta'], data['fn'], label='Fn')
    # plt.plot(data['theta'], data['ft'], label='Ft')
    # plt.title('Blade loading for TSR: ' + str(tsr))
    # plt.xlabel('Azimuth (deg)')
    # plt.ylabel('Fn and Ft [N/m]')
    # plt.legend()

    # fig, ax = plt.subplots()
    # ax.plot(data['alpha'], data['cl'], label='cl')
    # ax.scatter(data['alpha'], data['cd'], label='cd')
    # ax.set_title('Lift and Drag Coefficients')
    # plt.legend()

    fig, ax = plt.subplots()
    ax.plot(data['theta'], data['v_rel'])
    ax.set_xlabel('Theta')
    ax.set_ylabel('Relative Velocity [m/s]')

    plt.figure()
    plt.plot(data['theta'], data['wt'], label='Tangential induced velocities')
    plt.plot(data['theta'], data['wn'], label='Normal induced velocities')
    plt.title('Induced Velocities for TSR: ' + str(tsr))
    plt.xlabel('Azimuth (deg)')
    plt.ylabel('Wt and Wn')
    plt.legend

    plt.show()