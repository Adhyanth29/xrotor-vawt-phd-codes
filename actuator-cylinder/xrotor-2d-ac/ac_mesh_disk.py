# ac_mesh_disk.py - UNFINISHED prototype derived from actuator_cylinder_x.py.
#
# Explores replacing the actuator cylinder by a 2D actuator 'disk' (a line of point forces across the flow,
# x = const, -R/2 <= y < R/2) with a prescribed uniform streamwise loading (qx = C_T = 0.27). The iterative AC
# loop of actuator_cylinder_x.py is commented out. Not imported by vawt_engine.py / x_rotor_main.py and not used
# for any published result as far as can be told from the code.
# NOTE: as written the script does not run to completion: theta is the scalar placeholder 1, so the np.trapz call
# for cp in actuator_cylinder() raises a ValueError; the return statement also uses 'mp', which is never assigned,
# and the __main__ block indexes the returned tuple with a string (as in actuator_cylinder_x.py). Kept unchanged
# as a record of the attempt.
# dynamic_stall() is the same Beddoes-Leishman routine as in actuator_cylinder_x.py (see the comments there),
# with a slightly different default handling of the critical normal-force limits.
# Dependencies: numpy (np.trapz -> NumPy < 2), pandas, matplotlib.
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
plt.style.use('ggplot')
import os

# points(n, qx, qy, r): induced velocity of point forces along a line (prototype).
# Inputs : n [-] number of points; qx, qy [-] streamwise / lateral point-force strength (normalised, rho U^2);
#          r [-] radius (1).
# Outputs: mat_x, mat_y (n,) [-] - despite the names these are vectors: for each point j only the velocity
#          induced at its own evaluation point (xe, ye_j) by the force at (xo, yo_j) is computed (no n x n matrix).
def points(n, qx, qy, r):
    #To define the control points (discretising theta)
    # d_n: azimuthal step [rad] (not used further).
    d_n = 2*np.pi/n
    #theta = np.arange(d_theta/2, 2*np.pi, d_theta)      #arange = start, stop, step
    # Force positions: x = xo = 0.1, y = yo from -r/2 to r/2 in steps of r/n [-].
    xo = 0.1
    yo = np.arange(-r/2, r/2, r/n)  # force y positions (n,) [-]
    
    # Evaluation points: x = -0.0101 (upstream of the force line at x = 0.1), y scaled by 1.01 [-].
    xe = 1.01*-0.01
    ye = 1.01*yo  # evaluation y positions (n,) [-]
    #This is to avoid singularity issues at the cylinder boundaries
    
    #Now to find the influence coefficients/matrices
    mat_x = np.zeros([n, n])
    mat_y = np.zeros([n, n])
    
    # Separation vector (x, y) from force to evaluation point.
    x = xe-xo
    y = ye-yo
    
    #The following section could be vectorised to make the code run super fast ---- to do - Adhyanth
    # 2D point-force influence as implemented:
    #   u = -1/(2 pi) (qx x + qy y) / (x^2 + y^2),  v = -1/(2 pi) (qx y - qy x) / (x^2 + y^2)
    mat_x = -1/(2*np.pi)*(qx*x + qy*y)/(x**2 + y**2)
    mat_y = -1/(2*np.pi)*(qx*y - qy*x)/(x**2 + y**2)  # lateral induced velocity (n,) [-]
            #end of loop
    #end of loop
    return mat_x, mat_y

    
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
    
# dynamic_stall(alpha, time, chord, u_rel, polar, constants): Beddoes-Leishman dynamic-stall model, identical
# in structure to actuator_cylinder_x.dynamic_stall (inputs alpha [rad] (n,), time (n,), chord c/R, u_rel (n,),
# polar DataFrame alpha [deg]/cl/cd, dict of time constants Tp, Tf, Tv, Tvl; returns unsteady cl, cd (n,) of the
# last of n_iter repeated revolutions). Not called in this prototype.
def dynamic_stall(alpha, time, chord, u_rel, polar, constants):
    # Calculates dynamic stall using the Beddoes-Leishman Approach
    # Inputs
    # offset = 1.38 # degrees offset
    offset = 0  # degrees offset

    a = 343         # Speed of sound [m/s]
    n_iter = 10     # number of iterations
    n_el = len(alpha)

    # Define cyclic blade pitching oscillations
    dt = time[1] - time[0]      # Time Step
    ds = u_rel * dt / (chord/2)  # relative distance traveled by airfoil in semi-chords

    #extend to size for iterations
    alpha = np.tile(alpha, [1, n_iter])[0]
    time = np.tile(time, [1, n_iter])[0]
    u_rel = np.tile(u_rel, [1, n_iter])[0]
    ds = np.tile(ds, [1, n_iter])[0]

    # constants given directly from Beddoes model
    # Indicial step-response coefficients: phi(s) = 1 - A1 exp(-b1 s) - A2 exp(-b2 s).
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
    Ka = 0.75

    # Set constants from input variable
    Tp = constants['Tp']
    Tf = constants['Tf']
    Tv = constants['Tv']
    Tvl = constants['Tvl']

    # Polar
    alpha_st = np.deg2rad(polar.alpha + offset)
    cl_st = polar.cl
    cd_st = polar.cd
    # Static normal / chordwise force coefficients: cn = cl cos(alpha) + cd sin(alpha), cc = cl sin(alpha) - cd cos(alpha).
    cn_st = cl_st * np.cos(alpha_st) + cd_st * np.sin(alpha_st)
    cc_st = cl_st * np.sin(alpha_st) - cd_st * np.cos(alpha_st)

    # find linear range of airfoil between -5 and 5 degrees aoa
    a_range = np.where(((alpha_st >= np.deg2rad(-5)) & (alpha_st <= np.deg2rad(5))))

    # calculate zero lift aoa, and lift slope of linear region
    alpha_0 = np.interp(0, cl_st[a_range[0]], alpha_st[a_range[0]])
    cl_0 = np.interp(0, alpha_st[a_range[0]], cl_st[a_range[0]])
    cd_0 = np.interp(0, alpha_st[a_range[0]], cd_st[a_range[0]])
    cl_a = np.max(cl_st / (alpha_st - alpha_0))

    cn_0 = np.interp(0, alpha_st[a_range[0]], cn_st[a_range[0]])

    # Maximal normal force curve slope
    cn_a = np.max(cn_st / (alpha_st[a_range[0]] - alpha_0))

    # CN limit for vortex shedding
    cn_slope = np.gradient(cn_st, alpha_st)

    # Critical cn for vortex shedding: intended as 0.9 * cn where d(cn)/d(alpha) <= 0 first occurs within 0..-15 /
    # 0..15 deg. As coded, the first polar angle outside those ranges sets the limit to -1.5 / +1.5 and it is not
    # changed afterwards, so for a polar starting at -180 deg the limits are always -1.5 / +1.5.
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

    # theoretical separation location corrected for NANs
    # Static separation point (Kirchhoff): f = ( 2 sqrt( cn / (cn_a (alpha - alpha_0)) ) - 1 )^2, NaN -> 1.
    f_st = (2 * np.sqrt(cn_st / (cn_a * (alpha_st - alpha_0))) - 1)**2
    f_st[np.isnan(f_st)] = 1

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

    # Time marching of the attached-flow (deficiency functions X, Y; impulsive D), separated-flow (lags Tp, Tf;
    # Kirchhoff) and vortex (cv = cn_c (1 - (1 + sqrt f')^2/4), decay Tv) modules; final
    # cl = cn cos(alpha) + cc sin(alpha), cd = cn sin(alpha) - cc cos(alpha) + cd_0.
    for n in range(1, length):
        # d_alpha[n] = alpha[n] - alpha[n-1]
        d_alpha[n] = alpha[n-1] - alpha[n]
        ##### Module 1 - Attached flow: circulatory terms, impulsive terms due to angle of attack and pitch rate

        # circulatory
        x[n] = x[n - 1] * np.exp(-b1 * ds[n]) + A1 * d_alpha[n] * np.exp(-b1 * ds[n] / 2)
        y[n] = y[n - 1] * np.exp(-b2 * ds[n]) + A2 * d_alpha[n] * np.exp(-b2 * ds[n] / 2)
        alpha_e[n] = alpha[n] - x[n] - y[n]
        cn_c[n] = cn_a * (alpha_e[n] - alpha_0)

        # Impulsive
        d[n] = d[n - 1] * np.exp(-dt / (Ka * chord/a)) + \
               (d_alpha[n] - d_alpha[n - 1]) / dt * np.exp(-dt / (2 * Ka * chord / a))
        cn_i[n] = 3 * chord / u_rel[n] * (d_alpha[n] / dt - d[n])

        # Forces in attached flow
        cn_attached[n] = cn_c[n] + cn_i[n]
        cc_attached[n] = cn_a * (alpha_e[n] - alpha_0)**2

        ##### Module 2 - Separated flow: leading and trailing edge pressure response

        # Leading edge pressure response
        dp[n] = dp[n - 1] * np.exp(-ds[n] / Tp) + (cn_attached[n] - cn_attached[n - 1]) * np.exp(-ds[n] / (2 * Tp))
        cn_prime[n] = cn_attached[n] - dp[n]
        alpha_p[n] = (cn_prime[n] - cn_0) / cn_a
        f_p[n] = np.interp(alpha_p[n], alpha_st, f_st)

        # Trailing edge pressure response
        df[n] = df[n - 1] * np.exp(-ds[n] / Tf) + (f_p[n] - f_p[n - 1]) * np.exp(-ds[n] / (2 * Tf))
        f_prime[n] = f_p[n] - df[n]

        # Forces in separated flow
        cn_separated[n] = cn_a * ((1 + np.sqrt(f_prime[n]))/2)**2 * alpha_e[n] + cn_i[n]
        cc_separated[n] = eta * cn_a * (alpha_e[n] - alpha_0)**2 * np.sqrt(f_prime[n])

        ##### Module 3 - Vortex shedding
        # Criteria for dynamic stall vortex shedding

        # Time variable
        if (cn_prime[n] > cn_lim_pos) | (cn_prime[n] < cn_lim_neg):
            tau_v[n] = tau_v[n-1] + dt / (chord/2) * u_rel[n] * 0.45
        else:
            tau_v[n] = 0

        # Vortex normal force coefficient
        kn[n] = (1 + np.sqrt(f_prime[n]))**2 / 4
        cv[n] = cn_c[n] * (1 - kn[n])

        # Accumulated vortex normal force due to leading edge separation
        if ((tau_v[n] < Tvl) & (np.abs(cv[n]) - np.abs(cn[n-1]) > 0)):
            cn_vortex[n] = cn_vortex[n - 1] * np.exp(-ds[n] / Tv) + (cv[n] - cv[n - 1]) * np.exp(-ds[n] / (2 * Tv))
        else:
            cn_vortex[n] = cn_vortex[n - 1] * np.exp(-ds[n] / Tv)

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
    
#Actuator Cylinder calculation
# actuator_cylinder(b, tsr, c_r, ang_norm, polar, polar_pitch, theta_p, n, tip_correction, rho=1.225, ds_flag=0)
# Same signature as actuator_cylinder_x.actuator_cylinder (see there for the meaning and units of the inputs).
# In this prototype the blade-element iteration is commented out; a fixed C_T = 0.27 is used as uniform
# streamwise loading of the line of point forces, corrected with the modified-linear factor k_a and the tip
# factor. Intended outputs as in actuator_cylinder_x; NOTE: does not run through (see the file header).
def actuator_cylinder(b, tsr, c_r, ang_norm, polar, polar_pitch, theta_p, n, tip_correction, rho = 1.225, ds_flag = 0):

    # Non-dimensional frame: R = 1, U_inf = 1, chord = c/R, omega = lambda.
    r = 1 #normalised radius
    u_inf = 1
    chord = r*c_r
    omega = tsr*u_inf/r  # rotational speed in units of U_inf/R
    vx = 0
    vy = 0
    vt = 0
    vn = 0
    v_rel = 0
    alpha = np.ones(n)
    d_alpha = 0
    theta_p = 0  # NOTE: overrides the theta_p argument
    relax = 0.5 

    #Azimuthal angle and integrand matrices
    theta = 1
    mat_x = 1
    mat_y = 1

    #Loop conditions
    tol = 1e-3  # convergence tolerance (unused, loop commented out)
    dx = np.ones(n)
    dy = np.ones(n)
    max_iter = 1000
    iter = 0

    #Initiating variables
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
    

    # f: radial factor of the evaluation points (only used by the commented-out cylinder version).
    f = 1.001         #evaluation factor for point (to avoid singularity issues for at the edge of the AC)
    
    #obtaining discretized theta, and integrand matriced for the induced velocity
    #theta, mat_x, mat_y = points(n,  r)
    # Non-dimensional time (theta is still the scalar placeholder here).
    time = theta/omega
    
    #Dynamic Stall constants (from Beddoes-Leishman model)
    Tp = .8      # peak pressure - cn lag (number from delphine, replace with 0.8)
    Tf = 5         # Boundary layer = peak pressure lag (replace with 5)
    Tv = 5         # vortex decay constant (replace with 5)
    Tvl = 5        # trailing edge position, in semichords (replace with 5), or calculate better
    consts = {'Tp': Tp, 'Tf': Tf, 'Tv': Tv, 'Tvl': Tvl}

    # Commented-out iterative blade-element / AC loop (identical to actuator_cylinder_x.py).
    # while(np.any(dx>tol) or np.any(dy>tol)) and (iter < max_iter):
    #     #loop to iterate the induced velocites
        
    #     #velocites in cartesian
    #     vx = u_inf + u_inf*wx   #Velocity in X = ambient + induced
    #     vy = u_inf*wy           #Velocity in Y = ambient (0) + induced
        
    #     #Tangential and Normal velocities
    #     vt = vx*np.cos(theta) + vy*np.sin(theta) + omega*r       #Tangential
    #     vn = (vx*np.sin(theta) - vy*np.cos(theta))*np.cos(ang_norm)    #Normal (acts inwards and perpendicular to axis of the rotor)

    #     v_rel = np.sqrt(vt**2 + vn**2)


    #     #pitch of blade
    #     alpha = np.arctan(vn/vt) - theta_p
    #     d_alpha = np.rad2deg(alpha) + polar_pitch
        
    #     #Finding normal and tangential loads via interpolation
    #     if ds_flag == 1:
    #         cl, cd = dynamic_stall(alpha, time, chord, v_rel, polar, consts) 
    #     else:
    #         cl = np.interp(d_alpha, polar.alpha, polar.cl)
    #         cd = np.interp(d_alpha, polar.alpha, polar.cd)
    #     cm = np.interp(d_alpha, polar.alpha, polar.cm)

    #     lift = 1/2*rho*v_rel**2*chord*cl
    #     drag = 1/2*rho*v_rel**2*chord*cd
        
    #     #tangential and normal forces are obtained from the component diagram using pitch angle
        
    #     c_tan = cl*np.sin(alpha) - cd*np.cos(alpha)
    #     c_norm = cl*np.cos(alpha) + cd*np.sin(alpha)
        
    #     ft = lift*np.sin(alpha) - drag*np.cos(alpha)
    #     fn = (lift*np.cos(alpha) + drag*np.sin(alpha))
    #     mp = 0.5 * rho * v_rel ** 2 * chord**2 * cm

    #     #from here forces need to be calculated to find loading on each element as q (volume force)

    #     qt = -b*(fn*np.sin(theta_p) + ft*np.cos(theta_p))/(2*np.pi*rho*u_inf**2*r)/np.cos(ang_norm)
    #     qn = b*(fn*np.cos(theta_p) - ft*np.sin(theta_p))/(2*np.pi*rho*u_inf**2*r)

    #Thrust coeff
    # Prescribed thrust coefficient and modified-linear correction (Madsen et al. 2014, HAWC2):
    #   a = 0.0892 C_T^3 + 0.0544 C_T^2 + 0.2511 C_T - 0.0017,  k_a = 1/(1 - a).
    ct = 0.27
    a = 0.0892*ct**3 + 0.0544*ct**2 + 0.2511*ct - 0.0017   #uses both Ct=4a(1-a) as well as the glauert correction for a>0.3
                                                            # was implemented in the HAWC2 code
    ka = np.abs(1/(1-a))  # modified-linear correction factor k_a [-]
    # Uniform streamwise point-force strength qx = C_T, no lateral component.
    qx = ct
    qy = 0
    #To find induced velocities on the overall flowfield(wx would be updated with effect of cylinder regions)
    wx, wy = points(n, qx, qy, r)  # induced velocities (n,) [-] from the point forces

    
    #induced velocity due to cylinder (the two additional source terms)
    #f>1 = Region 3
    #f<1 = Region 2 (upwind and downwind cycles have different equations)

    # if f>1:
    #     for j in np.arange(int(n/2), n):
    #         wx[j] = wx[j] + qn[j] - qn[n - j]
    # elif f<1:
    #     for j in np.arange(0,int(n/2)):
    #         wx[j] = wx[j] + qn[j]
    #     for j in np.arange(int(n/2), n):
    #         wx[j] = wx[j] - qn[n - j]

    # Modified-linear correction and tip factor, w = k_a w / F; relaxation and change w.r.t. the zero initial field
    # (single pass, no iteration).
    wx = ka*wx/tip_correction
    wy = ka*wy/tip_correction
    
    #Relaxation factor
    wx = ((1 - relax) * wx + relax * wx_o)
    wy = ((1 - relax) * wy + relax * wy_o)
    
    dx = abs(wx - wx_o)
    dy = abs(wy - wy_o)
    wx_o = wx
    wy_o = wy
    #
    #print(iter)
    #End While
    # Induced velocity in blade-frame components (w_t, w_n) - placeholder theta = 1 here.
    wt = wx*np.cos(theta) + wy*np.sin(theta)     #Tangential induced velocity 
    wn = wx*np.sin(theta) - wy*np.cos(theta)
    
    #if iter < max_iter: # means it has converged
    # Power coefficient as in actuator_cylinder_x. Here fn = ft = 0 and theta is the scalar placeholder, so np.trapz
    # cannot integrate (ValueError: needs a 1-D array).
    temp = b * ((ft * np.cos(theta_p) + fn * np.sin(theta_p)) * omega * r) / (0.5 * rho * 2 * r * u_inf**3)/np.cos(ang_norm) 
    cp = 1 / (2 * np.pi) * np.trapz(temp, theta)
    print('ct ',ct)
    # else:
    #     print('dx', max(dx))
    #     print('dy', max(dy))
    #     print('ct ',ct)
    #     cp = np.nan 
    #     ct = np.nan

     #Normal induced velocity
    data = {'ct': ct, 'cp': cp, 'theta': np.rad2deg(theta), 'alpha': d_alpha, 'c_norm': c_norm,'cl': cl, 'cd': cd, 'v_rel': v_rel, 'c_tan': c_tan, 'wn': wn, 'wt': wt}
    
    return ct, cp, np.rad2deg(theta), d_alpha, fn, ft, mp, data

# Stand-alone test, copied from actuator_cylinder_x.py (lab-scale parameters, NACA0021 polar at Re 1.5e7).
# NOTE: does not run as written (see the file header).
if __name__ == '__main__':
    blades = 2
    tsr = 4
    chord = .075
    diameter = 1.5
    height = 1.5
    radius = diameter/2
    c_r = chord / radius
    # c_r = 0.14
    n_elements = 36
    # theta_1 = np.linspace(0,2*np.pi,n_elements)
    # pitch = np.deg2rad(10) * np.sin(theta_1 + np.pi/2)
    pitch = np.deg2rad(0)
    # Read in a polar
    cd = os.getcwd()

    u_inf = 4

    DSFlag = 0            # Dynamic Stall Flag

    # polarname = 'NACA_0021_T1_Re0.100_M0.00_N9.0_360_M.dat'
    filename = 'polars/' + 'NACA0021_Re1p5e7n6.xls'
    #polars = pd.read_csv(filename)
    polar = (pd.read_excel(filename))

    data = actuator_cylinder(blades, tsr, c_r, 0.523, polar, 0, 0, n_elements, 1)  # b, tsr, c_r, ang_norm = 30 deg, polar, polar_pitch, theta_p, n, tip_correction = 1
    #b, tsr, c_r, ang_norm, polar, polar_pitch, theta_p, n, tip_correction, rho = 1.225, ds_flag = 0):
    #blades, tsr_local[i], c_r,ang_normal, polarlocal,polar_angle_pitch[i,:],0, n_el,tip_correction,rho, ds_flag
    print('CT: '.format(data['ct']))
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