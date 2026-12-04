# AC_functions.py - helper library for the author's 3D actuator-cylinder / actuator-surface exploration
# (folder '3D Actuator Cylinder - XROTOR - Adhyanth'; exploratory PhD work). Not linked to a publication (exploratory / internal analysis).
#
# Contents
#   * 2D grid / mask helpers and plotting helpers (cart2pol, create_domain, check_circle, check_wake_initial,
#     check_outside, rotor, drawCirc, contour_plot, contour_plot_2, velocity_plot).
#   * A simple 2D actuator-cylinder (AC) flow-field reconstruction after Madsen (1982) with the linear solution
#     (rotor_loading, induced_velocity, average_neighbours). It evaluates the AC induction on a Cartesian grid
#     from a loading computed WITHOUT induction (geometric angle of attack) - a visualisation aid only.
#     The QBlade polar reader and a hard-coded user-specific Windows path suggest this part was inherited
#     from an earlier (third-party) MSc thesis code; kept unchanged.
#   * Point-force (actuator-surface element) kernels of the linearised Euler equations, taken from
#     Carlos Simao Ferreira's 3D AC code ('Carlos AC Code/3D AC/actuatorcylinder.py'):
#       actuator_surface_2d  -> 2D kernel (identical to Carlos' actuator_surface)
#       actuator_surface_3d  -> 3D kernel, velocities only (author's copy of Carlos' form)
#       actuator_surface3D   -> 3D kernel incl. pressure (verbatim copy of Carlos' actuator_surface3D)
#     These kernels give the POTENTIAL part of the induced field of a force element; the non-potential
#     'wake jump' of the streamwise velocity behind a loaded surface is NOT included and is added by hand
#     in the calling notebooks (e.g. 'wx - ct/4' inside, 'wx - ct/2' in the wake of a uniformly loaded AC).
#
# Conventions used by the kernels and the 3D notebooks (non-dimensional):
#   x = streamwise (freestream U_inf along +x), y = cross-flow, z = vertical (rotor axis); lengths / R,
#   velocities / U_inf, force per unit area q / (rho*U_inf^2) (Madsen's normalisation: a uniformly loaded 2D AC
#   has |q_n| = C_T/4, outward on the upwind half and inward on the downwind half, so that C_T = Int Q_n sin(theta)
#   dtheta = 4|q_n|; a single actuator disc / plate has q = C_T/2), pressure / (rho*U_inf^2). Review check: the 3D
#   kernel satisfies d(u,v,w)/dx = -grad(p) and is divergence- and curl-free away from the singular line; for a general
#   loaded surface the missing wake jump of u is q_x/|n_x| (n = unit normal), and the cross-flow loads need no extra
#   term (their trailing vorticity is contained in the (R - x) terms). The kernels are singular on the downstream half-line
#   y = z = 0, x > 0 through the force point ((R - x) -> 0), which is where the trailing wake of the element lies.
#
# Imported by: 3d_ac_*.ipynb, 3D_actuator_surface_test.ipynb, Scr_01_Demosntration_straight_wing_at_angle.ipynb,
# actuator_cylinder_3D_pres_load.py, ac_3D_xrotor.py. Requires numpy, pandas, matplotlib.
import pandas as pd
from matplotlib.patches import RegularPolygon
import numpy as np
from math import pi, sqrt
import matplotlib.pyplot as plt
import math


# Cartesian -> polar: returns radius rho = sqrt(x^2+y^2) and angle phi = atan2(y, x) [rad] (element-wise).
def cart2pol(x, y):
    rho = np.sqrt(x**2 + y**2)
    phi = np.arctan2(y, x)
    return rho, phi

# Build a 2D Cartesian grid (np.meshgrid of np.arange ranges, end values excluded).
# Returns (X, Y), each of shape (len(y_range), len(x_range)); units as given (dimensional in induced_velocity).
def create_domain(x_min, x_max, x_delta, y_min, y_max, y_delta):
    x_range = np.arange(x_min, x_max, x_delta)
    y_range = np.arange(y_min, y_max, y_delta)
    return np.meshgrid(x_range, y_range)

# Boolean mask: True for grid points inside (or on) the circle of 'radius' centred at (x_origin, y_origin),
# i.e. inside the 2D actuator cylinder.
def check_circle(x, y, x_origin, y_origin, radius):
    return ((x - x_origin) ** 2 + (y - y_origin) ** 2) <= radius ** 2

# Boolean mask of the initial (straight, undeflected) 2D AC wake: points outside the circle, downstream of
# the centre (x > x_origin) and within the projected width |y - y_origin| < radius. Freestream is along +x.
def check_wake_initial(x, y, x_origin, y_origin, radius):
    a = ((x - x_origin) ** 2 + (y - y_origin) ** 2) > radius ** 2
    b = x > x_origin
    c = y > (y_origin - radius)
    d = y < (y_origin + radius)
    return a*b*c*d

# Mask of points that are neither inside the cylinder nor in the wake: NOT(circle XOR wake).
# (circle and wake are disjoint, so XOR equals OR here.)
def check_outside(circle, wake):
    return np.invert(circle^wake)

# Annulus mask of half-width radius_delta around the circle, i.e. the grid cells lying on the actuator
# cylinder surface where the AC solution is singular / discontinuous.
def rotor(x, y, x_origin, y_origin, radius, radius_delta):
    return (((x - x_origin) ** 2 + (y - y_origin) ** 2) <= (radius+radius_delta) ** 2)*(((x - x_origin) ** 2 + (y - y_origin) ** 2) >= (radius-radius_delta) ** 2)

# Geometric angle of attack WITHOUT induction for a VAWT blade at azimuth theta [rad]:
#   alpha = atan( sin(theta) / (cos(theta) + TSR) ),  TSR = omega*R/U_inf [-]. Returned in rad
# (the degrees round trip is a no-op). Pitch is not included here.
def angle_of_attack_estimate(theta, TSR):
    aoa = np.degrees(np.arctan(np.sin(theta)/(np.cos(theta)+TSR)))
    return np.radians(aoa)

# Read a QBlade 360-deg extrapolated polar (.dat, data after 13 header lines, columns separated by 3 spaces).
# Returns a DataFrame with columns 'AoA' [deg], 'C_l' [-], 'C_d' [-]; the 'Minimum CD value' column is dropped.
def qblade_polar_360_reader(file_dir):
    raw_data = pd.read_csv(filepath_or_buffer=file_dir, sep='   ', header=13, engine='python')
    raw_keys = raw_data.keys()
    data = raw_data.rename(columns={raw_keys[0]: 'AoA', raw_keys[1]: 'C_l', raw_keys[2]: 'C_d'})
    data = data.drop(columns=['Minimum CD value'])
    return data

# Interpolate lift and drag coefficients at angle_of_attack [rad] from the QBlade polar file 'polar_dir'.
# Returns (cl, cd) with the shape of angle_of_attack.
def cl_cd(angle_of_attack, polar_dir):
    # NOTE: polar_folder_directory and polar_file_name are hard-coded (another user's local path) and UNUSED;
    # the polar actually read is 'polar_dir'.
    polar_folder_directory = r'C:\Users\Frank\Documents\@Master\@Thesis\Software\Qblade\QBlade 64bit v0.963 release\polars'
    polar_file_name = r'\NACA_0021_T1_Re0.120_M0.01_N9.0_360_M.dat'
    qpolar_360_data = qblade_polar_360_reader(file_dir=polar_dir)
    cl = np.interp(np.degrees(angle_of_attack), qpolar_360_data['AoA'], qpolar_360_data['C_l'])
    cd = np.interp(np.degrees(angle_of_attack), qpolar_360_data['AoA'], qpolar_360_data['C_d'])
    return cl, cd


# Blade loading of a 2D actuator-cylinder slice from the geometric (induction-free) angle of attack.
# Inputs: thetas azimuth [rad] (array), rho air density [kg/m^3], pitch_angle [rad], chord [m],
# V_infty freestream [m/s], radius R [m], B number of blades, omega [rad/s] (unused), d_theta azimuthal step [rad],
# TSR tip-speed ratio [-], polar_dir path to a QBlade 360 polar.
# Returns (in this order): Q_r, Q_t normalised radial/tangential volume forces (Madsen: Q = B*F/(2*pi*R*rho*U^2));
# F_r, F_t radial/tangential force per unit span [N/m]; aoa [rad]; C_l, C_d [-]; T_tot rotor-averaged
# thrust per unit span [N/m]; C_t_tot [-]; a_tot [-]; T local streamwise force [N/m]; C_t local [-]; a local [-];
# C_Fr, C_Ft force coefficients [-]. Exploratory/visualisation only (no induction iteration).
def rotor_loading(thetas, rho, pitch_angle, chord, V_infty, radius, B, omega, d_theta, TSR, polar_dir):
    aoa = angle_of_attack_estimate(thetas, TSR)
    C_l, C_d = cl_cd(angle_of_attack=aoa, polar_dir=polar_dir)
    V_rel = V_infty * TSR  # relative velocity approximated as the blade speed omega*R = TSR*U_inf (freestream and induction neglected) [m/s]
    L = 0.5 * rho * V_rel ** 2 * C_l * chord  # lift per unit span [N/m]
    D = 0.5 * rho * V_rel ** 2 * C_d * chord  # drag per unit span [N/m]
    inflow_angle = aoa + pitch_angle  # angle used to project L, D onto the radial/tangential directions [rad]
    F_r = L * np.cos(inflow_angle) + D * np.sin(inflow_angle)  # radial (normal) force per unit span [N/m]
    F_t = L * np.sin(inflow_angle) - D * np.cos(inflow_angle)  # tangential force per unit span [N/m]
    T = F_t * np.cos(thetas) - F_r * np.sin(thetas)  # streamwise (thrust-direction) component of the blade force [N/m]
    C_Fr = F_r / (0.5 * rho * V_infty ** 2 * 2*pi*radius)  # F_r / (0.5 rho U^2 * 2 pi R) [-]
    C_Ft = F_t / (0.5 * rho * V_infty ** 2 * 2 * pi * radius)
    C_t = T / (0.5 * rho * V_infty ** 2 * 2*pi*radius)  # local thrust coefficient [-]
    # a from the momentum relation C_T = 4a(1-a): a = (-4 + sqrt(16 - 16*C_t))/8 = (-1 + sqrt(1 - C_t))/2.
    # NOTE: this is the root with the opposite sign to the usual a = (1 - sqrt(1 - C_T))/2 (gives a <= 0).
    a = (-4 + np.sqrt(16 - 16 * C_t)) / 8
    # Rotor-averaged streamwise force per unit span: T_tot = B/(2*pi) * sum(F_t*cos(theta) - F_r*sin(theta)) * d_theta.
    T_tot = B * np.sum((F_t * np.cos(thetas) - F_r * np.sin(thetas))*d_theta) / 2 / pi
    C_t_tot = T_tot / (0.5 * rho * V_infty ** 2 * 2*pi*radius)
    a_tot = (-4 + sqrt(16 - 16 * C_t_tot)) / 8
    # Normalised volume forces of Madsen's AC (per unit span, scaled by rho*U_inf^2):
    #   Q_r = B*F_r/(2*pi*R*rho*U_inf^2),  Q_t = -B*F_t/(2*pi*R*rho*U_inf^2).
    Q_r = B * F_r / (2 * pi * radius * rho * V_infty ** 2)
    Q_t = -B * F_t / (2 * pi * radius * rho * V_infty ** 2)
    return Q_r, Q_t, F_r, F_t, aoa, C_l, C_d, T_tot, C_t_tot, a_tot, T, C_t, a, C_Fr, C_Ft

# Smooth the induced-velocity fields on the actuator surface: every grid cell flagged in 'rotor' is replaced
# by the nan-mean of its 8 neighbours (rotor cells themselves are excluded by setting them to nan).
# Inputs w_x, w_y: 2D arrays (grid shape), rotor: boolean annulus mask. Returns the modified (w_x, w_y)
# (arrays are also modified in place).
def average_neighbours(w_x, w_y, rotor):
    rotor_idx = np.where(rotor)
    w_x_rotor = w_x * np.invert(rotor)
    w_x_rotor[w_x_rotor == 0] = np.nan
    # NOTE: the neighbour list repeats [i+1, j-1] and omits [i-1, j+1] (same for w_y below).
    w_x_mean = np.nanmean(
        [w_x_rotor[rotor_idx[0] + 1, rotor_idx[1]], w_x_rotor[rotor_idx[0] + 1, rotor_idx[1] - 1],
         w_x_rotor[rotor_idx[0] - 1, rotor_idx[1]], w_x_rotor[rotor_idx[0] - 1, rotor_idx[1] - 1],
         w_x_rotor[rotor_idx[0], rotor_idx[1] + 1], w_x_rotor[rotor_idx[0] + 1, rotor_idx[1] + 1],
         w_x_rotor[rotor_idx[0], rotor_idx[1] - 1], w_x_rotor[rotor_idx[0] + 1, rotor_idx[1] - 1]
         ],
        axis=0)
    w_x[rotor_idx] = w_x_mean

    # NOTE: w_y_rotor is built from w_x (not w_y), so the w_y smoothing uses w_x neighbour values.
    w_y_rotor = w_x * np.invert(rotor)
    w_y_rotor[w_y_rotor == 0] = np.nan
    w_y_mean = np.nanmean(
        [w_y_rotor[rotor_idx[0] + 1, rotor_idx[1]], w_y_rotor[rotor_idx[0] + 1, rotor_idx[1] - 1],
         w_y_rotor[rotor_idx[0] - 1, rotor_idx[1]], w_y_rotor[rotor_idx[0] - 1, rotor_idx[1] - 1],
         w_y_rotor[rotor_idx[0], rotor_idx[1] + 1], w_y_rotor[rotor_idx[0] + 1, rotor_idx[1] + 1],
         w_y_rotor[rotor_idx[0], rotor_idx[1] - 1], w_y_rotor[rotor_idx[0] + 1, rotor_idx[1] - 1]
         ],
        axis=0)
    w_y[rotor_idx] = w_y_mean
    return w_x, w_y

# Induced velocity field of a 2D actuator cylinder on the grid (x, y), after Madsen's linear solution.
# Inputs: Q_r, Q_t normalised volume forces at the azimuths 'thetas' (shape (n_theta,)); x, y grid [m] (2D);
# x_origin, y_origin rotor centre [m]; x_delta, y_delta grid spacing [m]; circle, wake, outside boolean region
# masks (from check_circle / check_wake_initial / check_outside); d_theta [rad]; rotor annulus mask; the remaining
# inputs are passed on to rotor_loading to evaluate the loading at the azimuth hit by a horizontal line y.
# Returns w_x, w_y (total induced velocities / U_inf) and their per-region parts (circ, wake, out).
# Formulae (Madsen 1982 / Madsen et al. 2014), with points on the cylinder at (x, y) = (-sin(theta), cos(theta)):
#   w_x = 1/(2pi) Int Q_r [(x+sin t) sin t - (y-cos t) cos t] / [(x+sin t)^2 + (y-cos t)^2] dt
#       + 1/(2pi) Int Q_t [(x+sin t) cos t + (y-cos t) sin t] / [...] dt   (+ wake terms below)
#   w_y = 1/(2pi) Int Q_r [(x+sin t) cos t + (y-cos t) sin t] / [...] dt
#       - 1/(2pi) Int Q_t [(x+sin t) sin t - (y-cos t) cos t] / [...] dt
# Inside the cylinder w_x additionally gets -Q_r(theta_u) - Q_t(theta_u)*y/sqrt(1-y^2) with theta_u = arccos(y)
# (upwind loading on the same horizontal line); in the wake the downwind contribution at -arccos(y) is added too.
def induced_velocity(Q_r, Q_t, x, y, x_origin, y_origin, x_delta, y_delta, circle, wake, outside, thetas, d_theta, rho, pitch_angle, chord, V_infty, radius, B, rotor, omega, TSR, polar_dir):
    # Coordinates normalised by the rotor radius; trailing axis added so the azimuthal integral becomes a sum over axis 2.
    x_norm = x/radius  # x/R [-]
    y_norm = y/radius  # y/R [-]

    x_new = x_norm[:, :, np.newaxis]
    y_new = y_norm[:, :, np.newaxis]

    # Region 1 (inside cylinder): integral terms + upwind jump terms (rotor_loading()[0] = Q_r, [1] = Q_t at theta = arccos(y/R)).
    # Induced velocity within actuator cylinder
    w_x_circ = (1 / (2 * pi) * np.sum(Q_r * ((x_new + np.sin(thetas)) * np.sin(thetas) - (y_new - np.cos(thetas)) * np.cos(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2) +
                1 / (2 * pi) * np.sum(Q_t * ((x_new + np.sin(thetas)) * np.cos(thetas) + (y_new - np.cos(thetas)) * np.sin(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2) -
                rotor_loading(thetas=np.arccos(y_norm), rho=rho, pitch_angle=pitch_angle, chord=chord, V_infty=V_infty,
                              radius=radius, B=B, omega=omega, d_theta=d_theta, TSR=TSR, polar_dir=polar_dir)[0] -
                rotor_loading(thetas=np.arccos(y_norm), rho=rho, pitch_angle=pitch_angle,
                              chord=chord, V_infty=V_infty, radius=radius, B=B, omega=omega, d_theta=d_theta,TSR=TSR,
                              polar_dir=polar_dir)[1] * y_norm / (np.sqrt(1 - y_norm ** 2))) * circle
    w_x_circ = np.nan_to_num(w_x_circ, nan=0.0)

    w_y_circ = (1 / (2 * pi) * np.sum(Q_r * ((x_new + np.sin(thetas)) * np.cos(thetas) + (y_new - np.cos(thetas)) * np.sin(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2) -
                1 / (2 * pi) * np.sum(Q_t * ((x_new + np.sin(thetas)) * np.sin(thetas) - (y_new - np.cos(thetas)) * np.cos(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2)) * circle
    w_y_circ = np.nan_to_num(w_y_circ, nan=0.0)

    # Region 2 (wake): integral terms + upwind (theta = +arccos) and downwind (theta = -arccos) jump terms.
    # Induced velocity inside the wake
    w_x_wake = (1 / (2 * pi) * np.sum(Q_r * ((x_new + np.sin(thetas)) * np.sin(thetas) - (y_new - np.cos(thetas)) * np.cos(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2) +
                1 / (2 * pi) * np.sum(Q_t * ((x_new + np.sin(thetas)) * np.cos(thetas) + (y_new - np.cos(thetas)) * np.sin(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2) -
                rotor_loading(thetas=np.arccos(y_norm), rho=rho, pitch_angle=pitch_angle, chord=chord, V_infty=V_infty,
                              radius=radius, B=B, omega=omega, d_theta=d_theta, TSR=TSR, polar_dir=polar_dir)[0] -
                rotor_loading(thetas=np.arccos(y_norm), rho=rho, pitch_angle=pitch_angle,
                              chord=chord, V_infty=V_infty, radius=radius, B=B, omega=omega, d_theta=d_theta, TSR=TSR,
                              polar_dir=polar_dir)[1]* y_norm / (np.sqrt(1 - y_norm ** 2)) +
                rotor_loading(thetas=-np.arccos(y_norm), rho=rho, pitch_angle=pitch_angle, chord=chord, V_infty=V_infty,
                              radius=radius, B=B, omega=omega, d_theta=d_theta, TSR=TSR, polar_dir=polar_dir)[0] -
                rotor_loading(thetas=-np.arccos(y_norm), rho=rho, pitch_angle=pitch_angle,
                              chord=chord, V_infty=V_infty, radius=radius, B=B, omega=omega, d_theta=d_theta, TSR=TSR,
                              polar_dir=polar_dir)[1] * y_norm / (np.sqrt(1 - y_norm ** 2))) * wake
    w_x_wake = np.nan_to_num(w_x_wake, nan=0.0)

    w_y_wake = (1 / (2 * pi) * np.sum(Q_r * ((x_new + np.sin(thetas)) * np.cos(thetas) + (y_new - np.cos(thetas)) * np.sin(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2) -
                1 / (2 * pi) * np.sum(Q_t * ((x_new + np.sin(thetas)) * np.sin(thetas) - (y_new - np.cos(thetas)) * np.cos(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2)) * wake
    w_y_wake = np.nan_to_num(w_y_wake, nan=0.0)

    # Region 3 (outside rotor and wake): integral terms only.
    # Induced velocity outside the rotor and wake
    w_x_out = (1 / (2 * pi) * np.sum(Q_r * ((x_new + np.sin(thetas)) * np.sin(thetas) - (y_new - np.cos(thetas)) * np.cos(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2) +
               1 / (2 * pi) * np.sum(Q_t * ((x_new + np.sin(thetas)) * np.cos(thetas) + (y_new - np.cos(thetas)) * np.sin(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2)) * outside

    w_y_out = (1 / (2 * pi) * np.sum(Q_r * ((x_new + np.sin(thetas)) * np.cos(thetas) + (y_new - np.cos(thetas)) * np.sin(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2) -
               1 / (2 * pi) * np.sum(Q_t * ((x_new + np.sin(thetas)) * np.sin(thetas) - (y_new - np.cos(thetas)) * np.cos(thetas)) / ((x_new + np.sin(thetas)) ** 2 + (y_new - np.cos(thetas)) ** 2) * d_theta, axis=2)) * outside

    # Combine induced velocities for x and y
    w_x = w_x_circ + w_x_wake + w_x_out
    w_y = w_y_circ + w_y_wake + w_y_out

    # The kernel is singular at the four points of the cylinder on the axes; replace them by the average of the
    # two neighbouring grid values (coordinates rounded to 5 decimals to allow exact comparisons).
    # Fix nan at origin due to divide by zero
    x = np.around(x, decimals=5)
    y = np.around(y, decimals=5)

    w_x[(x == radius) * (y == y_origin)] = np.average(
        [float(w_x[(x == np.around(radius + x_delta, decimals=5)) * (y == y_origin)]),
         float(w_x[(x == np.around(radius - x_delta, decimals=5)) * (y == y_origin)])])

    w_x[(x == -radius) * (y == y_origin)] = np.average(
        [float(w_x[(x == np.around(-radius + x_delta, decimals=5)) * (y == y_origin)]),
         float(w_x[(x == np.around(-radius - x_delta, decimals=5)) * (y == y_origin)])])

    w_x[(x == x_origin) * (y == radius)] = np.average(
        [float(w_x[(y == np.around(radius + y_delta, decimals=5)) * (x == x_origin)]),
         float(w_x[(y == np.around(radius - y_delta, decimals=5)) * (x == x_origin)])])

    w_x[(x == x_origin) * (y == -radius)] = np.average(
        [float(w_x[(y == np.around(-radius + y_delta, decimals=5)) * (x == x_origin)]),
         float(w_x[(y == np.around(-radius - y_delta, decimals=5)) * (x == x_origin)])])

    w_x, w_y = average_neighbours(w_x, w_y, rotor)
    # w_x = np.nan_to_num(w_x, nan=0.0)
    # w_y = np.nan_to_num(w_y, nan=0.0)

    return w_x, w_y, w_x_circ, w_x_wake, w_x_out, w_y_circ, w_y_wake, w_y_out

# Draw the actuator-cylinder outline (dashed circle of 'radius' at (centX, centY)) on axis ax, with two
# triangular arrow heads at angle (angle_ + theta2_) and +180 deg [deg] indicating the sense of rotation.
def drawCirc(ax,radius,centX,centY,angle_,theta2_,color_='blue'):
    # ========Circle
    circle = plt.Circle((centX, centY), radius, fill=False, color=color_, linestyle='--')
    ax.add_patch(circle)

    #========Create the arrow head
    endX=centX+(radius)*np.cos(np.radians(theta2_+angle_)) #Do trig to determine end position
    endY=centY+(radius)*np.sin(np.radians(theta2_+angle_))

    ax.add_patch(                    #Create triangle as arrow head
        RegularPolygon(
            (endX, endY),            # (x,y)
            3,                       # number of vertices
            radius/9,                # radius
            np.radians(angle_+theta2_),     # orientation
            color=color_
        )
    )

    endX = centX + (radius) * np.cos(np.radians(theta2_ + angle_ + 180))  # Do trig to determine end position
    endY = centY + (radius) * np.sin(np.radians(theta2_ + angle_ + 180))

    ax.add_patch(  # Create triangle as arrow head
        RegularPolygon(
            (endX, endY),  # (x,y)
            3,  # number of vertices
            radius / 9,  # radius
            np.radians(angle_ + theta2_ + 180),  # orientation
            color=color_
        )
    )

# Pseudo-colour plot of a scalar field u on grid (x, y) with the rotor circle (radius in plot units) overlaid.
# Returns the QuadMesh. contour_plot_2 below is an identical copy used for x-z planes.
def contour_plot(x,y,u, radius, title, bar_label, xlabel, ylabel):
    fig, ax = plt.subplots()
    fig.set_tight_layout(True)
    plt.contour(x, y, u, linewidths=0, colors='k')
    cs = plt.pcolormesh(x, y, u)
    drawCirc(ax, radius=radius, centX=0, centY=0, angle_=0, theta2_=1135, color_='black')
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    fig.colorbar(cs, ax=ax, orientation='horizontal', label=bar_label)
    return cs

def contour_plot_2(x,z,u, radius, title, bar_label, xlabel, ylabel):
    fig, ax = plt.subplots()
    fig.set_tight_layout(True)
    plt.contour(x, z, u, linewidths=0, colors='k')
    cs = plt.pcolormesh(x, z, u)
    drawCirc(ax, radius=radius, centX=0, centY=0, angle_=0, theta2_=1135, color_='black')
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    fig.colorbar(cs, ax=ax, orientation='horizontal', label=bar_label)
    return cs

# Simple line plot helper: y vs x with axis labels and title.
def velocity_plot(x,y,x_axis,y_axis,title):
    fig, ax = plt.subplots()
    fig.set_tight_layout(True)
    ax.plot(x,y)
    ax.set_xlabel(x_axis)
    ax.set_ylabel(y_axis)
    ax.set_title(title)
    ax.grid(True)
    
# 2D actuator-surface element (Carlos Simao Ferreira): pressure and velocity at target (xt, yt) induced by a
# force per unit area (fx, fy) applied on an element of size 'area' at (eta, zeta), from the linearised 2D Euler
# equations (potential part only):
#   p = (fx*dx + fy*dy) / (2*pi*|d|^2) * area
#   u = -(fx*dx + fy*dy) / (2*pi*|d|^2) * area
#   v = -(fx*dy - fy*dx) / (2*pi*|d|^2) * area,   d = (xt - eta, yt - zeta)
# Non-dimensional: lengths / R, f / (rho*U_inf^2), u, v / U_inf, p / (rho*U_inf^2). corenormalization is a tiny
# number added to |d|^2 to avoid division by zero. Broadcasts over numpy arrays (sum the result over elements).
def actuator_surface_2d(xt,yt,eta,zeta,fx,fy,area, corenormalization = 10e-15):
    # this function calculates the pressure and velocity field at a point xt,yt
    # induced by a force distribution per unit area fx,fy located at point eta,zeta in a element with area

    p = -1/(2*np.pi)*(-fx*(xt-eta)-fy*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area
    
    u = -1/(2*np.pi)*(+fx*(xt-eta)+fy*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area
    
    v = -1/(2*np.pi)*(-fy*(xt-eta)+fx*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area

    return p,u,v

# 3D actuator-surface element kernel (velocities only). Target point (xe, ye, ze); force element at (x0, y0, z0)
# with force per unit area (qx, qy, qz) / (rho*U_inf^2) and element area 'area' (pass 1 and multiply the sum by
# the element area outside, as the notebooks do). Returns the induced velocities (mx, my, mz) / U_inf.
# Same expressions as Carlos' actuator_surface3D (see below); freestream along +x.
def actuator_surface_3d(xe, ye, ze, x0, y0, z0, qx, qy, qz, area, corenormalization = 10e-15):
    

    #Now to find the influence coefficients/matrices

    # Relative position of the target with respect to the force element.
    x = xe - x0
    y = ye - y0
    z = ze - z0
    
    # normalize core for issues of divide-by-zero
    
    # Shift each coordinate away from zero by ~corenormalization (sign(0) = 0 gives +eps) to avoid 0/0.
    x = x+2*np.sign(x)*corenormalization+corenormalization
    y = y+2*np.sign(y)*corenormalization+corenormalization
    z = z+2*np.sign(z)*corenormalization+corenormalization
    
    # Distance target-element (plus eps).
    R = np.sqrt(x**2 + y**2 + z**2) + corenormalization
    
    #Implementation from Paper - seems to be numerically unstable causing it to be unstable close to the actuator surface
    # mx = (-1/(4*np.pi)*(qx*x + qy*y + qz*z)/R**3)*area  #+ qx
    
    # my = (-1/(4*np.pi)*qx*y/R**3 \
    #     + 1/(4*np.pi)*qy*((y**2 - R**2)*(R - x) + y**2*R)/(R**3*(R - x)**2)\
    #     + 1/(4*np.pi)*qz*z*y*(2*R - x)/(R**3*(R - x)**2))*area #+ qy
    
    # mz = (-1/(4*np.pi)*qx*z/R**3 \
    #     + 1/(4*np.pi)*qz*((z**2 - R**2)*(R - x) + z**2*R)/(R**3*(R - x)**2) \
    #     + 1/(4*np.pi)*qy*z*y*(2*R - x)/(R**3*(R - x)**2))*area #+ qz
    
        
    # #Carlos' implementation - this implementation writes the equations in a different form such that the terms with
    # with the dominant force in that direction does not blow up as easily
    # Velocity induced by a point force (potential part), x = streamwise (R = |r|):
    #   u = A*[ -qx*x/(4 pi R^3) + (qy*y+qz*z)*x/(4 pi R^3 (R-x)) + (qy*y+qz*z)*(x/R-1)/(4 pi R (R-x)^2) ]
    #   v = A*[ -qx*y/(4 pi R^3) - qy/(4 pi R (R-x)) + (qy*y+qz*z)*y/(4 pi R^3 (R-x)) + (qy*y+qz*z)*y/(4 pi R^2 (R-x)^2) ]
    #   w = same as v with (y, qy) -> (z, qz).
    # The (R-x) terms are singular on the downstream half-line through the element (trailing wake of the
    # cross-flow force components).
    mx = (-qx*x/(4*np.pi*(R)**(3))+(qy*y+qz*z)*x/(4*np.pi*(R)**(3)*(R-x))+(qy*y+qz*z)*(x/R-1)/(4*np.pi*R*(R-x)**2))*area 
    
    my = (-qx*y/(4*np.pi*(R)**(3))-qy/(4*np.pi*R*(R-x))+(qy*y+qz*z)*y/(4*np.pi*R**(3)*(R-x))+(qy*y+qz*z)*y/(4*np.pi*(x**2 + y**2 + z**2)*(R-x)**2))*area 
    
    mz = (-qx*z/(4*np.pi*(R)**(3))-qz/(4*np.pi*R*(R-x))+(qy*y+qz*z)*z/(4*np.pi*R**(3)*(R-x))+(qy*y+qz*z)*z/(4*np.pi*(x**2 + y**2 + z**2)*(R-x)**2))*area
    
    #### THE R squared term in Y and Z changed a lot with how the values behaved. Replacing that with x^2+y^2+z^2 makes it much better. The corenormalisation changes a lot of these things
                    
    return mx, my, mz

# Return the element of the SORTED array 'array' closest to 'value' (used to look up the cone radius at a
# target height). Requires 'math' (imported above).
def find_nearest(array,value):
    idx = np.searchsorted(array, value, side="left")
    if idx > 0 and (idx == len(array) or math.fabs(value - array[idx-1]) < math.fabs(value - array[idx])):
        return array[idx-1]
    else:
        return array[idx]
    
# 3D actuator-surface element kernel incl. pressure - verbatim copy of Carlos Simao Ferreira's
# actuator_surface3D ('Carlos AC Code/3D AC/actuatorcylinder.py'). Inputs as actuator_surface_3d, with target
# (xt, yt, zt), element at (x0, y0, z0), force per unit area (fx, fy, fz). Returns (p, u, v, w):
#   p = (fx*x + fy*y + fz*z) / (4 pi r^3) * area  (pressure / (rho U_inf^2)); u, v, w as in actuator_surface_3d.
def actuator_surface3D(xt,yt,zt,x0,y0,z0,fx,fy,fz,area, corenormalization = 10e-15):
    # this function calculates the pressure and velocity field at a point xt,yt,zt
    # induced by a force distribution per unit area fx,fy,fz located at point x0,y0,z0 in a element with area
    # corenormalization is to avoid the divide by zero problem of the function

    x = xt-x0
    y = yt-y0
    z = zt-z0 
    
    # normalize core for issues of divide-by-zero
    
    x = x+2*np.sign(x)*corenormalization+corenormalization
    y = y+2*np.sign(y)*corenormalization+corenormalization
    z = z+2*np.sign(z)*corenormalization+corenormalization
    rsquared = x**2+y**2+z**2
    r=np.sqrt(rsquared)+corenormalization

    p = (fx*x+fy*y+fz*z)/(4*np.pi*(r)**(3))*area 
    u = (-fx*x/(4*np.pi*(r)**(3))+(fy*y+fz*z)*x/(4*np.pi*(r)**(3)*(r-x))+(fy*y+fz*z)*(x/r-1)/(4*np.pi*r*(r-x)**2))*area 
    v=(-fx*y/(4*np.pi*(r)**(3))-fy/(4*np.pi*r*(r-x))+(fy*y+fz*z)*y/(4*np.pi*r**(3)*(r-x))+(fy*y+fz*z)*y/(4*np.pi*(rsquared)*(r-x)**2))*area 
    w=(-fx*z/(4*np.pi*r**(3))-fz/(4*np.pi*r*(r-x))+(fy*y+fz*z)*z/(4*np.pi*r**(3)*(r-x))+(fy*y+fz*z)*z/(4*np.pi*(rsquared)*(r-x)**2))*area

    return p,u,v,w