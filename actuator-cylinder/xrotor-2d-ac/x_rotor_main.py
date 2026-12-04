# x_rotor_main.py - driver of the 2D actuator-cylinder (2DAC) model for the X-Rotor.
#
# Reads the blade control-section table, refines it into horizontal slices (vawt_engine), runs the slice-wise 2D AC
# (vawt_engine.model -> actuator_cylinder_x.actuator_cylinder), writes a results workbook and, for the one-way
# aero -> structure coupling, a time series of blade point loads for Simcenter (structural/motion model of the
# scaled X-Rotor), including a start-up rpm ramp.
# Not linked to a publication by direct evidence. The same type of model is described as '2DAC' in WES 2024 (Giri Ajay et al., 'Aerodynamic model comparison for an
# X-shaped VAWT', doi:10.5194/wes-9-453-2024) and in the XROTOR deliverables D2.3/D2.4 - possibly related, not confirmed (see actuator_cylinder_x.py header); the settings in the
# __main__ block below are those of the LAB-SCALE X-Rotor (D = 1.5 m at the tips, NACA0021 polar at Re 8.5e4,
# U_inf = 4 m/s, lambda = 4, 2 blades) used for the Simcenter coupling.
#
# Inputs (relative to the working directory): XRotor_scaled_blade_control_points.xls (blade table, see
# vawt_engine.define_geometry_blade_description), polars/<name>.xls (polar tables from polars/create_polar.ipynb).
# Outputs: simulations_benchmark/case_XRotor_Uinf_<U>_tsr_<10*tsr>_pitch_<pitch>.xls (workbook, see
# calculate_solution_performance), a Simcenter load CSV written to an ABSOLUTE Windows/OneDrive path (hard-coded),
# figures/Upper_tip_1vsTheta.eps, and the side outputs of vawt_engine.model (cp_ct_height.csv, figures/Cp_CtvsHeight.eps).
# Folders 'simulations_benchmark' and 'figures' must exist. Writing .xls requires an old pandas with the xlwt engine.
# Run: python x_rotor_main.py (from this folder).
import numpy as np
import vawt_engine as vawt
import matplotlib.pyplot as plt
import pandas as pd
#plt.style.use('ggplot')
import os


# calculate_solution_performance(filecasename, blade_data, blades, n_el, polars, polar_angle_pitch, omega, Uinf, rho, ds_flag=0)
# Runs the slice-wise 2D AC for one operating point, writes the results workbook and builds the Simcenter load
# time series.
# Inputs : filecasename - path of the output .xls; blade_data - dict from vawt_engine.define_geometry_blade_description;
#          blades [-]; n_el [-] azimuthal elements per slice; polars - polar DataFrame (alpha [deg], cl, cd, cm);
#          polar_angle_pitch (N, n_el) [deg] pitch offsets; omega [rad/s]; Uinf [m/s]; rho [kg/m^3]; ds_flag 0/1.
# Outputs: cp, ct [-] rotor coefficients; area [m^2] frontal area; df - DataFrame of the Simcenter load time series
#          (columns listed at its definition below).
# Workbook sheets: Simulation_properties (N blades, R, A, lambda, omega, U, rho, C_P, C_T, P [MW], T [MN]);
# Blade_elements_description; Blade_elements_dimensions; Section_pitch_degrees, InflowAngle_degrees (angle of
# attack incl. pitch offset), NormalForce_N_per_m, TangentialForce_N_per_m, PitchingMoment_Nm_per_m (rows = slices,
# columns = azimuth [deg]); Local_performance (slice area, C_P, C_T).
def calculate_solution_performance(filecasename, blade_data, blades, n_el, polars,polar_angle_pitch, omega, Uinf, rho, ds_flag = 0):

    # Tip radius [m] (largest element end radius) and tip-speed ratio lambda = omega R_tip / U_inf.
    max_radius= np.max(blade_data['radius_end'])
    tsr_value = omega*max_radius/Uinf  # tip-speed ratio at the tip [-]
    el = np.sqrt(blade_data['dheight']**2+blade_data['dradius']**2)  # element length along the blade [m] (not used further)
    # Slice-wise 2D AC of the whole rotor (see vawt_engine.model for all returned arrays; loads are (N, n_el)).
    cp,ct, area, theta, blade_section_fn, blade_section_ft,blade_section_mp, blade_section_alpha,cp_local,ct_local,area_local = vawt.model(blade_data['height'], blade_data['radius'], blade_data['dheight'], blade_data['chord'],blade_data['angle'],blade_data['bladelength'], blades, n_el, polars,polar_angle_pitch, omega,Uinf, rho, ds_flag)


    scale_force = 0.5*Uinf**2*rho  # dynamic-pressure scale [Pa] (not used further)
    df_blade_section_fn = pd.DataFrame(blade_section_fn, columns = theta)
    df_blade_section_ft = pd.DataFrame(blade_section_ft, columns = theta)
    df_blade_section_mp = pd.DataFrame(blade_section_mp, columns = theta)
    df_blade_section_alpha = pd.DataFrame(blade_section_alpha, columns = theta)
    # Summary table; P = 0.5 rho A U^3 C_P [MW], T = 0.5 rho A U^2 C_T [MN].
    df_main_properties_simulation = pd.DataFrame([blades,max_radius, area,tsr_value,omega , Uinf, rho, cp,ct,area*cp*Uinf**3*rho*0.5/1e6,area*ct*Uinf**2*rho*0.5/1e6], 
        index = ['N Blades', 'Radius (m)', 'Area (m^2)' ,'Tip Speed ratio','Rotational speed (rad/s)' , 'Uinf (m/s)', 'Air density (kg/m^3)', 'Power coefficient','Thrust coefficient','Power (MW)','Thrust (MN)'],
        columns= ['Value'])

    df_blade_section_pitch = pd.DataFrame(polar_angle_pitch, columns = theta)

    df_blade_description_1 = pd.DataFrame(np.transpose([blade_data['section'],blade_data['airfoil']]),
        columns=['Blade name', 'Airfoil polar'])
    df_blade_description_2 = pd.DataFrame(np.transpose([blade_data['height'], blade_data['radius'],np.sqrt(blade_data['dheight']**2+blade_data['dradius']**2),blade_data['height_end'][:,0],blade_data['height_end'][:,1], blade_data['radius_end'][:,0], blade_data['radius_end'][:,1],blade_data['chord'], blade_data['angle']]),
        columns=['Y mid-section (m)', 'X mid-section (m)','Element lentgh (m)','Y start (m)','Y end (m)', 'X start (m)','X end (m)','chord (m)', 'angle_to_normal (rad)'])


    df_local_performance = pd.DataFrame(np.transpose([area_local,cp_local,ct_local]),
        columns=['Area covered by blade section','CP local','CT local'])


    with pd.ExcelWriter(filecasename) as writer:  
        df_main_properties_simulation.to_excel(writer, sheet_name='Simulation_properties')
        df_blade_description_1.to_excel(writer, sheet_name='Blade_elements_description')
        df_blade_description_2.to_excel(writer, sheet_name='Blade_elements_dimensions')
        df_blade_section_pitch.to_excel(writer, sheet_name='Section_pitch_degrees')
        df_blade_section_alpha.to_excel(writer, sheet_name='InflowAngle_degrees')
        df_blade_section_fn.to_excel(writer, sheet_name='NormalForce_N_per_m')
        df_blade_section_ft.to_excel(writer, sheet_name='TangentialForce_N_per_m')
        df_blade_section_mp.to_excel(writer, sheet_name='PitchingMoment_Nm_per_m')
        df_local_performance.to_excel(writer, sheet_name='Local_performance')  
        
        
        # --- Simcenter input: time series of aerodynamic point loads on the blades (one-way coupling) ---
        # Time axis: dt = 1 ms, rotor at rest for 'delay' s, logistic (sigmoid) rpm ramp of t_ramp s, then constant rpm,
        # total t_end = 30 s + delay.
        #Setting up simcenter - input files for aero loads
    # Setup time domain
    dt = 0.001  # time step [s]
    t_start = 0  # start time [s]
    delay = 5  # rotor at rest before the ramp [s]
    t_end = 30 + delay  # end time [s]
    time = np.arange(t_start, t_end, dt)  # time vector [s]

    t_ramp = 10  # ramp duration [s]

    rpm_start = 0  # initial rotor speed [rpm]
    # Final rpm of the ramp = operating rotor speed of the AC solution; blade 1 starts at azimuth theta_start [deg].
    rpm_end = omega*60/(2*np.pi)  # final rotor speed [rpm]
    theta_start = 90  # initial azimuth of blade 1 [deg]

    # Time-series arrays (length = number of time steps). rot_vel [rpm]; omega [rad/s] (NOTE: overwrites the omega
    # argument, already used above); theta_1 / theta_b2 [deg] azimuth of blade 1 / blade 2 (180 deg apart).
    # Point loads [N]: prefix lb = lower blade, ub = upper blade; 1..4 = load station along the blade (1 = at the
    # tip, see the slice indices in the loop); suffix _fn / _ft = normal / tangential; no suffix = blade 1, _2 = blade 2.
    rot_vel = np.zeros(len(time))
    omega = np.zeros(len(time))
    theta_1 = np.zeros(len(time))
    theta_b2 = np.zeros(len(time))
    lb1_fn = np.zeros(len(time))
    lb2_fn = np.zeros(len(time))
    lb3_fn = np.zeros(len(time))
    lb4_fn = np.zeros(len(time))
    lb1_ft = np.zeros(len(time))
    lb2_ft = np.zeros(len(time))
    lb3_ft = np.zeros(len(time))
    lb4_ft = np.zeros(len(time))
    ub1_fn = np.zeros(len(time))
    ub2_fn = np.zeros(len(time))
    ub3_fn = np.zeros(len(time))
    ub4_fn = np.zeros(len(time))
    ub1_ft = np.zeros(len(time))
    ub2_ft = np.zeros(len(time))
    ub3_ft = np.zeros(len(time))
    ub4_ft = np.zeros(len(time))
    
    lb1_fn_2 = np.zeros(len(time))
    lb2_fn_2 = np.zeros(len(time))
    lb3_fn_2 = np.zeros(len(time))
    lb4_fn_2 = np.zeros(len(time))
    lb1_ft_2 = np.zeros(len(time))
    lb2_ft_2 = np.zeros(len(time))
    lb3_ft_2 = np.zeros(len(time))
    lb4_ft_2 = np.zeros(len(time))
    ub1_fn_2 = np.zeros(len(time))
    ub2_fn_2 = np.zeros(len(time))
    ub3_fn_2 = np.zeros(len(time))
    ub4_fn_2 = np.zeros(len(time))
    ub1_ft_2 = np.zeros(len(time))
    ub2_ft_2 = np.zeros(len(time))
    ub3_ft_2 = np.zeros(len(time))
    ub4_ft_2 = np.zeros(len(time))

    # Steepness [1/s] of the logistic ramp: rpm(t) = rpm_start + (rpm_end - rpm_start) / (1 + exp(-k (t - delay - t_ramp/2))).
    # constants for S-growth logistics ramp / sigmoid curve to go between rpms.
    k = 1.5

    for i, t in enumerate(time):
        if t < delay:
            rot_vel[i] = rpm_start
        elif delay <= t < (t_ramp + delay):
            x = t - delay
            x_0 = t_ramp / 2
            # rot_vel[i] = rpm_start + accel * x
            drpm = rpm_end - rpm_start
            rot_vel[i] = rpm_start + drpm / (1 + np.exp(-k * (x - x_0)))
        else:
            rot_vel[i] = rpm_end

        omega[i] = rot_vel[i] * 2 * np.pi / 60  # rotor speed [rad/s]
        # Azimuth integration: theta_1(t_i) = theta_1(t_{i-1}) + omega(t_i) dt [deg], wrapped to 0..360; blade 2 lags by 180 deg.
        if i == 0:
            theta_1[i] = theta_start # + np.rad2deg(omega[i]*t)
        else:
            theta_1[i] = theta_1[i-1] + np.rad2deg(omega[i] * (t - time[i-1]))

        theta_b2[i] = theta_1[i] - 180
        theta_1[i] = np.mod(theta_1[i], 360)
        theta_b2[i] = np.mod(theta_b2[i], 360)
        # b1_fn[i] = np.interp(theta_1[i], theta, blade_section_fn)
        # b1_ft[i] = np.interp(theta_1[i], theta, blade_section_ft)
        # b2_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn)
        # b2_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft)
        
        # Point loads [N] = AC force per unit blade span [N/m] of selected slices, interpolated at the current azimuth,
        # times the segment length of the Simcenter beam model: 0.1625 m for the lower blade and 0.25 m for the upper blade
        # (4 segments each, cf. the commented test loads below). Slice indices: lower blade 0, 23, 36, 49; upper blade
        # 139, 110, 97, 84 (index 0 / 139 = first / last slice of the blade table; their position depends on the
        # 'Refinement' column of the blade table). NOTE: np.interp is not periodic, so azimuths outside the first/last
        # element centre (e.g. 0-2.5 deg at n_el = 72) take the end values.
        # #ACTUAL LOADS TO BE CALCULATED
        # #upwind side blades
        lb1_fn[i] = np.interp(theta_1[i], theta, blade_section_fn[0]*0.1625)  #0.1625 is the section length of the blade
        lb2_fn[i] = np.interp(theta_1[i], theta, blade_section_fn[23]*0.1625)
        lb3_fn[i] = np.interp(theta_1[i], theta, blade_section_fn[36]*0.1625)
        lb4_fn[i] = np.interp(theta_1[i], theta, blade_section_fn[49]*0.1625)
        lb1_ft[i] = np.interp(theta_1[i], theta, blade_section_ft[0]*0.1625)
        lb2_ft[i] = np.interp(theta_1[i], theta, blade_section_ft[23]*0.1625)
        lb3_ft[i] = np.interp(theta_1[i], theta, blade_section_ft[36]*0.1625)
        lb4_ft[i] = np.interp(theta_1[i], theta, blade_section_ft[49]*0.1625)
        ub1_fn[i] = np.interp(theta_1[i], theta, blade_section_fn[139]*0.25)  #0.25 is the section length of the upper blades
        ub2_fn[i] = np.interp(theta_1[i], theta, blade_section_fn[110]*0.25)
        ub3_fn[i] = np.interp(theta_1[i], theta, blade_section_fn[97]*0.25)
        ub4_fn[i] = np.interp(theta_1[i], theta, blade_section_fn[84]*0.25)
        ub1_ft[i] = np.interp(theta_1[i], theta, blade_section_ft[139]*0.25)
        ub2_ft[i] = np.interp(theta_1[i], theta, blade_section_ft[110]*0.25)
        ub3_ft[i] = np.interp(theta_1[i], theta, blade_section_ft[97]*0.25)
        ub4_ft[i] = np.interp(theta_1[i], theta, blade_section_ft[84]*0.25)
        
        # Blade 2: same slices, evaluated at its own azimuth theta_b2.
        #downwind side blades
        lb1_fn_2[i] = np.interp(theta_b2[i], theta, blade_section_fn[0]*0.1625)
        lb2_fn_2[i] = np.interp(theta_b2[i], theta, blade_section_fn[23]*0.1625)
        lb3_fn_2[i] = np.interp(theta_b2[i], theta, blade_section_fn[36]*0.1625)
        lb4_fn_2[i] = np.interp(theta_b2[i], theta, blade_section_fn[49]*0.1625)
        lb1_ft_2[i] = np.interp(theta_b2[i], theta, blade_section_ft[0]*0.1625)
        lb2_ft_2[i] = np.interp(theta_b2[i], theta, blade_section_ft[23]*0.1625)
        lb3_ft_2[i] = np.interp(theta_b2[i], theta, blade_section_ft[36]*0.1625)
        lb4_ft_2[i] = np.interp(theta_b2[i], theta, blade_section_ft[49]*0.1625)
        ub1_fn_2[i] = np.interp(theta_b2[i], theta, blade_section_fn[139]*0.25)
        ub2_fn_2[i] = np.interp(theta_b2[i], theta, blade_section_fn[110]*0.25)
        ub3_fn_2[i] = np.interp(theta_b2[i], theta, blade_section_fn[97]*0.25)
        ub4_fn_2[i] = np.interp(theta_b2[i], theta, blade_section_fn[84]*0.25)
        ub1_ft_2[i] = np.interp(theta_b2[i], theta, blade_section_ft[139]*0.25)
        ub2_ft_2[i] = np.interp(theta_b2[i], theta, blade_section_ft[110]*0.25)
        ub3_ft_2[i] = np.interp(theta_b2[i], theta, blade_section_ft[97]*0.25)
        ub4_ft_2[i] = np.interp(theta_b2[i], theta, blade_section_ft[84]*0.25)
        
        
        #TEST LOADS FOR THE ONE-WAY COUPLING
        # #upwind side blades
        # lb1_fn[i] = 1*0.65*0.75  # Load/rad/m * length * radius
        # lb2_fn[i] = 1*0.4875*0.5625
        # lb3_fn[i] = 1*0.325*0.375
        # lb4_fn[i] = 1*0.1625*0.1875
        # lb1_ft[i] = 1*0.65*0.75
        # lb2_ft[i] = 1*0.4875*0.5625
        # lb3_ft[i] = 1*0.325*0.375
        # lb4_ft[i] = 1*0.1625*0.1875
        # ub1_fn[i] = 1*1*0.75 
        # ub2_fn[i] = 1*0.75*0.5625
        # ub3_fn[i] = 1*0.5*0.375
        # ub4_fn[i] = 1*0.25*0.1875
        # ub1_ft[i] = 1*1*0.75
        # ub2_ft[i] = 1*0.75*0.5625
        # ub3_ft[i] = 1*0.5*0.375
        # ub4_ft[i] = 1*0.25*0.1875
        
        # #downwind side blades
        # lb1_fn_2[i] = -1*0.65*0.75
        # lb2_fn_2[i] = -1*0.4875*0.5625
        # lb3_fn_2[i] = -1*0.325*0.375
        # lb4_fn_2[i] = -1*0.1625*0.1875
        # lb1_ft_2[i] = -1*0.65*0.75
        # lb2_ft_2[i] = -1*0.4875*0.5625
        # lb3_ft_2[i] = -1*0.325*0.375
        # lb4_ft_2[i] = -1*0.1625*0.1875
        # ub1_fn_2[i] = -1*1*0.75 
        # ub2_fn_2[i] = -1*0.75*0.5625
        # ub3_fn_2[i] = -1*0.5*0.375
        # ub4_fn_2[i] = -1*0.25*0.1875
        # ub1_ft_2[i] = -1*1*0.75
        # ub2_ft_2[i] = -1*0.75*0.5625
        # ub3_ft_2[i] = -1*0.5*0.375
        # ub4_ft_2[i] = -1*0.25*0.1875
        
        # # # #OPPOSITE LOADS TO BE CALCULATED
        # # #upwind side blades
        # lb1_fn_2[i] = np.interp(theta_1[i], theta, blade_section_fn[0]*0.1625)  #0.1625 is the section length of the blade
        # lb2_fn_2[i] = np.interp(theta_1[i], theta, blade_section_fn[23]*0.1625)
        # lb3_fn_2[i] = np.interp(theta_1[i], theta, blade_section_fn[36]*0.1625)
        # lb4_fn_2[i] = np.interp(theta_1[i], theta, blade_section_fn[49]*0.1625)
        # lb1_ft_2[i] = np.interp(theta_1[i], theta, blade_section_ft[0]*0.1625)
        # lb2_ft_2[i] = np.interp(theta_1[i], theta, blade_section_ft[23]*0.1625)
        # lb3_ft_2[i] = np.interp(theta_1[i], theta, blade_section_ft[36]*0.1625)
        # lb4_ft_2[i] = np.interp(theta_1[i], theta, blade_section_ft[49]*0.1625)
        # ub1_fn_2[i] = np.interp(theta_1[i], theta, blade_section_fn[139]*0.25)  #0.25 is the section length of the upper blades
        # ub2_fn_2[i] = np.interp(theta_1[i], theta, blade_section_fn[110]*0.25)
        # ub3_fn_2[i] = np.interp(theta_1[i], theta, blade_section_fn[97]*0.25)
        # ub4_fn_2[i] = np.interp(theta_1[i], theta, blade_section_fn[84]*0.25)
        # ub1_ft_2[i] = np.interp(theta_1[i], theta, blade_section_ft[139]*0.25)
        # ub2_ft_2[i] = np.interp(theta_1[i], theta, blade_section_ft[110]*0.25)
        # ub3_ft_2[i] = np.interp(theta_1[i], theta, blade_section_ft[97]*0.25)
        # ub4_ft_2[i] = np.interp(theta_1[i], theta, blade_section_ft[84]*0.25)
        
        # #downwind side blades
        # lb1_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn[0]*0.1625)
        # lb2_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn[23]*0.1625)
        # lb3_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn[36]*0.1625)
        # lb4_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn[49]*0.1625)
        # lb1_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft[0]*0.1625)
        # lb2_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft[23]*0.1625)
        # lb3_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft[36]*0.1625)
        # lb4_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft[49]*0.1625)
        # ub1_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn[139]*0.25)
        # ub2_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn[110]*0.25)
        # ub3_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn[97]*0.25)
        # ub4_fn[i] = np.interp(theta_b2[i], theta, blade_section_fn[84]*0.25)
        # ub1_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft[139]*0.25)
        # ub2_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft[110]*0.25)
        # ub3_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft[97]*0.25)
        # ub4_ft[i] = np.interp(theta_b2[i], theta, blade_section_ft[84]*0.25)
        
    #THIS IS VERY CLUTTERED. NEED TO GET THIS ARRANGED IN A BETTER MANNER LATER
    #
    # Simcenter load table: time [s], blade-1 azimuth [deg], rotor speed [rpm] and the 32 point-load columns [N].
    df= pd.DataFrame({'time (s)': time, 'theta (deg)': theta_1, 'rpm (rev/min)': rot_vel, 'lb1_fn (N)':lb1_fn, 'lb2_fn (N)':lb2_fn, 'lb3_fn (N)':lb3_fn, 'lb4_fn (N)':lb4_fn, 'lb1_ft (N)':lb1_ft, 'lb2_ft (N)':lb2_ft, 'lb3_ft (N)':lb3_ft, 'lb4_ft (N)':lb4_ft, 'ub1_fn (N)': ub1_fn, 'ub2_fn (N)': ub2_fn, 'ub3_fn (N)': ub3_fn, 'ub4_fn (N)': ub4_fn, 'ub1_ft (N)': ub1_ft, 'ub2_ft (N)':ub2_ft, 'ub3_ft (N)':ub3_ft, 'ub4_ft (N)':ub4_ft, 'lb1_fn_2 (N)':lb1_fn_2, 'lb2_fn_2 (N)':lb2_fn_2, 'lb3_fn_2 (N)':lb3_fn_2, 'lb4_fn_2 (N)':lb4_fn_2, 'lb1_ft_2 (N)':lb1_ft_2, 'lb2_ft_2 (N)':lb2_ft_2, 'lb3_ft_2 (N)':lb3_ft_2, 'lb4_ft_2 (N)':lb4_ft_2, 'ub1_fn_2 (N)': ub1_fn_2, 'ub2_fn_2 (N)': ub2_fn_2, 'ub3_fn_2 (N)': ub3_fn_2, 'ub4_fn_2 (N)': ub4_fn_2, 'ub1_ft_2 (N)': ub1_ft_2, 'ub2_ft_2 (N)':ub2_ft_2, 'ub3_ft_2 (N)':ub3_ft_2, 'ub4_ft_2 (N)':ub4_ft_2})

    # write datafile
    # NOTE: hard-coded absolute Windows/OneDrive output folder and a fixed file name (the '250_rpm' in the name is
    # not updated with the actual rpm of the run); adapt before use.
    #out_folder = os.getcwd() + '\\to_simcenter\\'
    out_folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\XROTOR Design\\XRotor_beam_elements\\Scaled_model_test\\motion\\'
    df.to_csv(out_folder + 'ac_0_pitch_250_rpm_ramp_10sec_33p5total.csv')

    return cp,ct, area, df

# --- Stand-alone run: lab-scale X-Rotor, one operating point ---
if __name__ == '__main__':
    # TU Delft house-style colours.
    cyan = '#00A6D6'
    dark_blue = '#0066a2'
    light_blue = '#82d7c6'
    green = '#00a390'
    light_green = '#99d28c'
    red = '#c3312f'
    orange = '#eb7245'
    yellow = '#f1be3e'
    #loading blade control points
    # Blade control-section table -> refined slices ('Refinement' column = sub-elements per original section).
    file_blade_shape = 'XRotor_scaled_blade_control_points.xls'
    blade_description = pd.read_excel(file_blade_shape)
    refinementinput = np.array(blade_description['Refinement'])
    blade_data = vawt.define_geometry_blade_description(blade_description, refinement = refinementinput)
    
    # read polars
    polars=[]

    
    # Single polar for all slices (straight, constant-section blade of the lab-scale rotor).
    #For straight blade
    filename = 'polars/' + 'NACA0021_Re8p5e4n6.xls'
    #polars = pd.read_csv(filename)
    polars = (pd.read_excel(filename))
    
    # For a tapered blade (full-scale X-Rotor, NACA0025 -> NACA0008) one polar per original section would be read
    # (list); NOTE: vawt_engine.model currently passes the same 'polars' object to every slice.
    #For tapered blade
    # for i,polarname in enumerate(blade_data['airfoil']):
    #     # print(polarname)
    #     filename = 'polars/'+polarname
    #     # polars.append(pd.read_csv(filename, skiprows=12, delim_whitespace=True, names=['alpha', 'cl', 'cd', 'CDp','CM','Top_Xtr','Bot_Xtr']))
    #     polars.append(pd.read_excel(filename))
    
    
    #defining turbine properties
    # Operating point.
    blades = 2
    tsr = 4  # tip-speed ratio at the blade tip [-]
    u_inf = 4  # freestream velocity [m/s]
    rho = 1.225  # air density [kg/m^3]
    
    # Dynamic Stall activation   
    ds_flag = 0     # (0 for no dynamic stall model (default), 1 to use dynamic stall)
    
    
    # chord = .075
    # diameter = 1.5
    # height = 1.5
    # radius = diameter/2
    # c_r = chord / radius
    # c_r = 0.14
    n_elements = 72  # azimuthal elements per slice (5 deg)
    # theta_1 = np.linspace(0,2*np.pi,n_elements)
    # pitch = np.deg2rad(10) * np.sin(theta_1 + np.pi/2)
    # Collective pitch offset of the upper (Top) blades; positive = larger angle of attack in the upwind half = leading
    # edge towards the rotation axis (positive beta of WES 2024), see actuator_cylinder_x. NOTE: converted to radians
    # here, but the value is added to the angle of attack in DEGREES inside the AC (polar_pitch); only consistent for
    # pitch = 0.
    pitch = np.deg2rad(0)
    # Read in a polar
    cd = os.getcwd()
    max_radius = np.max(blade_data['radius_end'])  # tip radius [m]
    print('Max Radius (m)', max_radius)
    
    #Run case
    # Rotor speed [rad/s] from the tip-speed ratio at the tip radius.
    omega = tsr*u_inf/max_radius
    
    #setting pitch angle
    # Pitch offset per section: BottomBlade -> polar_angle[0] = 0, TopBlade -> polar_angle[1] = pitch (only the upper
    # blades are pitched, as in the XROTOR studies); expanded to (N, n_el) per slice and azimuth.
    list_active_sections = ['BottomBlade','TopBlade']
    polar_angle = np.zeros([2,1])  # pitch offsets of the two sections listed above
    polar_angle[0,0] = 0
    polar_angle[1,0] = pitch
    polar_angle_pitch = vawt.set_pitch_angle_in_polar(blade_data['section'], list_active_sections, polar_angle, n_elements)
    
    
    # Output workbook name, e.g. simulations_benchmark/case_XRotor_Uinf_4_tsr_40_pitch_0.0.xls.
    folder = 'simulations_benchmark'
    filecasename = folder + '/' + 'case_XRotor_Uinf_'+ str(u_inf)+ '_tsr_' + str(tsr*10) + '_pitch_' + str(pitch) + '.xls'  # output workbook path
    
    cp, ct, area, df = calculate_solution_performance(filecasename, blade_data, blades, n_elements, polars,polar_angle_pitch, omega, u_inf, rho, ds_flag)
    print(filecasename)
    print('CP: ', cp)
    print('CT:', ct)
    print('Area:', area)
    print('Max F_normal:', np.amax(df['ub1_fn (N)']))
    print('Min F_normal:', np.amin(df['ub1_fn (N)']))

    # #Setting up simcenter - input files for aero loads
    # # Setup time domain
    # dt = 0.001
    # t_start = 0
    # delay = 3.5
    # t_end = 30 + delay
    # time = np.arange(t_start, t_end, dt)

    # t_ramp = 10

    # rpm_start = 0
    # rpm_end = 250
    # theta_start = 90

    # rot_vel = np.zeros(len(time))
    # omega = np.zeros(len(time))
    # theta = np.zeros(len(time))
    # theta_b2 = np.zeros(len(time))
    # b1_fn = np.zeros(len(time))
    # b1_ft = np.zeros(len(time))
    # b2_fn = np.zeros(len(time))
    # b2_ft = np.zeros(len(time))

    # # constants for S-growth logistics ramp / sigmoid curve to go between rpms.
    # k = 1.5

    # for i, t in enumerate(time):
    #     if t < delay:
    #         rot_vel[i] = rpm_start
    #     elif delay <= t < (t_ramp + delay):
    #         x = t - delay
    #         x_0 = t_ramp / 2
    #         # rot_vel[i] = rpm_start + accel * x
    #         drpm = rpm_end - rpm_start
    #         rot_vel[i] = rpm_start + drpm / (1 + np.exp(-k * (x - x_0)))
    #     else:
    #         rot_vel[i] = rpm_end

    #     omega[i] = rot_vel[i] * 2 * np.pi / 60
    #     if i == 0:
    #         theta[i] = theta_start # + np.rad2deg(omega[i]*t)
    #     else:
    #         theta[i] = theta[i-1] + np.rad2deg(omega[i] * (t - time[i-1]))

    #     theta_b2[i] = theta[i] - 180
    #     theta[i] = np.mod(theta[i], 360)
    #     theta_b2[i] = np.mod(theta_b2[i], 360)
    #     b1_fn[i] = np.interp(theta[i], ac_data['theta'], ac_data['fn'])
    #     b1_ft[i] = np.interp(theta[i], ac_data['theta'], ac_data['ft'])
    #     b2_fn[i] = np.interp(theta_b2[i], ac_data['theta'], ac_data['fn'])
    #     b2_ft[i] = np.interp(theta_b2[i], ac_data['theta'], ac_data['ft'])
    # #
    #df = pd.DataFrame({'time (s)': time, 'theta (deg)': theta, 'rpm (rev/min)': rot_vel, 'fn_b1 (N)': b1_fn,
    #                    'ft_b1 (N)': b1_ft, 'fn_b2 (N)': b2_fn, 'ft_b2 (N)': b2_ft})

    # # write datafile
    # out_folder = os.getcwd() + '\\to_simcenter\\'
    # # out_folder = 'D:\\TUDelft\\PitchVAWTDesign\\Structural Analysis\\Simcenter\\motion\\'
    # df.to_csv(out_folder + 'ac_0_pitch_250_rpm_ramp_10sec_33p5total.csv')

    # Diagnostic plots: blade-1 lower-tip normal point load vs time; upper-tip normal load of blades 1 and 2 vs
    # azimuth (saved as figures/Upper_tip_1vsTheta.eps); rotor-speed ramp vs time.
    fig, ax = plt.subplots()
    ax.plot(df['time (s)'], df['lb1_fn (N)'], 'k', label='Blade 1')
    #ax.plot(df['time (s)'], df['lb1_fn_2 (N)'], 'b--', label='Blade 2')
    ax.set_xlabel('Time [s]')
    ax.set_ylabel('Normal Force [N]')
    ax.tick_params(axis='both', labelsize=18)
    plt.tight_layout()
    ax.set_ylim([-2, 2])
    ax.legend(loc='upper center', ncol=2, fontsize=16)

    fig, ax = plt.subplots()
    ax.plot(df['theta (deg)'], df['ub1_fn (N)'], '.', label='Blade 1')
    ax.plot(df['theta (deg)'], df['ub1_fn_2 (N)'], '.', label='Blade 2')
    ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    ax.set_ylabel('Normal loads at Upper blade tips [N]', fontsize = 18)
    ax.tick_params(axis='both', labelsize=16)
    plt.grid()
    plt.tight_layout()
    ax.set_ylim([-4, 4])
    ax.set_xlim([0, 360])
    ax.legend(loc='upper center', ncol=2, fontsize=12)
    fig.savefig("figures/Upper_tip_1vsTheta.eps", dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'eps', transparent = True)
    # ax.plot(ac_data['theta'], ac_data['fn'], 'k', label='$F_n$')
    # ax.plot(ac_data['theta'], ac_data['ft'], 'b--', label='$F_t$')
    # ax.set_xlabel('$\\theta$ [deg]')
    # ax.set_ylabel('Force [N]')
    # ax.set_xticks([0, 45, 90, 135, 180, 225, 270, 315, 360])
    # ax.set_xlim([0, 360])
    # ax.tick_params(axis='both', labelsize=18)
    # plt.tight_layout()
    # ax.legend(fontsize=16)

    fig, ax = plt.subplots()
    ax.plot(df['time (s)'], df['rpm (rev/min)'], 'k')
    ax.set_xlabel('Time [s]')
    ax.set_ylabel('Rotational Speed [rpm]')
    ax.tick_params(axis='both', labelsize=18)
    plt.tight_layout()

    plt.show()
    
    # print('ub1-ub1_2 =', np.amax(abs(df['ub1_fn (N)'] - df['ub1_fn_2 (N)'])))
    # print('ub2-ub2_2 =', np.amax(abs(df['ub2_fn (N)'] - df['ub2_fn_2 (N)'])))
    # print('ub3-ub3_2 =', np.amax(abs(df['ub3_fn (N)'] - df['ub3_fn_2 (N)'])))
    # print('ub4-ub4_2 =', np.amax(abs(df['ub4_fn (N)'] - df['ub4_fn_2 (N)'])))
    
    # print('lb1-lb1_2 =', np.amax(abs(df['lb1_fn (N)'] - df['lb1_fn_2 (N)'])))
    # print('lb2-lb2_2 =', np.amax(abs(df['lb2_fn (N)'] - df['lb2_fn_2 (N)'])))
    # print('lb3-lb3_2 =', np.amax(abs(df['lb3_fn (N)'] - df['lb3_fn_2 (N)'])))
    # print('lb4-lb4_2 =', np.amax(abs(df['lb4_fn (N)'] - df['lb4_fn_2 (N)'])))
    
    # print('ub1-ub1_2 =', np.amax(abs(df['ub1_ft (N)'] - df['ub1_ft_2 (N)'])))
    # print('ub2-ub2_2 =', np.amax(abs(df['ub2_ft (N)'] - df['ub2_ft_2 (N)'])))
    # print('ub3-ub3_2 =', np.amax(abs(df['ub3_ft (N)'] - df['ub3_ft_2 (N)'])))
    # print('ub4-ub4_2 =', np.amax(abs(df['ub4_ft (N)'] - df['ub4_ft_2 (N)'])))

    # print('lb1-lb1_2 =', np.amax(abs(df['lb1_ft (N)'] - df['lb1_ft_2 (N)'])))
    # print('lb2-lb2_2 =', np.amax(abs(df['lb2_ft (N)'] - df['lb2_ft_2 (N)'])))
    # print('lb3-lb3_2 =', np.amax(abs(df['lb3_ft (N)'] - df['lb3_ft_2 (N)'])))
    # print('lb4-lb4_2 =', np.amax(abs(df['lb4_ft (N)'] - df['lb4_ft_2 (N)'])))

    #DSFlag = 0            # Dynamic Stall Flag

    # polarname = 'NACA_0021_T1_Re0.100_M0.00_N9.0_360_M.dat'
    # polarname = 'NACA_0021_T1_Re2.000_M0.00_N9.0_360_V.dat'
    # # polarname = '2piSinalpha_cd0.dat'
    # filename = cd + '\\polars\\' + polarname
    # polar = pd.read_csv(filename, skiprows=14, delim_whitespace=True, names=['alpha', 'cl', 'cd'])

    # data = ac.actuator_cylinder(c_r, u_inf, tsr, n_elements, blades, polar)
    # print('CP: {:.2f} CT: {:.2f}'.format(data['cp'], data['ct']))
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


    # plt.show()