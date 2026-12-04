# x_rotor_main.py - main script of the (EXPLORATORY) 3D actuator-cylinder model for the scaled X-Rotor and
# generation of aerodynamic load time series for a Simcenter 3D Motion aero-elastic model (one-way coupling).
#
# Reads the blade geometry table, runs vawt_engine.model (actuator_cylinder_3D slices over the height), writes an
# Excel summary to 'simulations/' and a CSV of point loads (8 points per blade, normal and tangential, 2 blades)
# versus time during a start-up ramp to a hard-coded, user-specific folder used by the Simcenter model
# (XROTOR Design / XRotor_beam_elements / Scaled_model_test / motion). Context: internal structural /
# aero-elastic work on the lab-scale X-Rotor (D = 1.5 m, c = 0.075 m, lambda = 4, U_inf = 4 m/s, the rotor size also
# described in WES 2025). Not linked to a publication (exploratory / internal analysis).
# Near-identical to 'Actuator Cylinder - XROTOR - Adhyanth/x_rotor_main.py' (2D AC), differing in the AC module,
# the polar (Re 1.5e7 instead of 8.5e4), n_elements = 36, rpm_end = 205 and the output names ('ac3D_...').
# Output figures (figures/Upper_tip_1vsTheta.png) are working plots.
# Run: python x_rotor_main.py (inputs listed in the NOTE of the __main__ block).
import numpy as np
import vawt_engine as vawt
import matplotlib.pyplot as plt
import pandas as pd
plt.style.use('ggplot')
import os


# Run the strip-theory AC model for one operating point, write the results to Excel and build the time series
# of discrete blade loads for the Simcenter 3D Motion model.
# Inputs: filecasename output Excel path; blade_data dict from vawt_engine.define_geometry_blade_description;
# blades number of blades; n_el azimuthal elements; polars static polar DataFrame; polar_angle_pitch
# (n_elements, n_el) pitch added to alpha [deg]; omega [rad/s]; Uinf [m/s]; rho [kg/m^3]; ds_flag dynamic stall.
# Returns cp, ct [-], area [m^2] and the load time-series DataFrame df (also written to CSV, see below).
def calculate_solution_performance(filecasename, blade_data, blades, n_el, polars,polar_angle_pitch, omega, Uinf, rho, ds_flag = 0):

    max_radius= np.max(blade_data['radius_end'])  # maximum (tip) radius R [m]
    tsr_value = omega*max_radius/Uinf  # tip-speed ratio omega*R/U_inf [-]
    el = np.sqrt(blade_data['dheight']**2+blade_data['dradius']**2)  # element lengths along the blade [m] (unused)
    # Run the model (see vawt_engine.model for the meaning of the outputs).
    cp,ct, area, theta, blade_section_fn, blade_section_ft,blade_section_mp, blade_section_alpha,cp_local,ct_local,area_local = vawt.model(blade_data['height'], blade_data['radius'], blade_data['dheight'], blade_data['chord'],blade_data['angle'],blade_data['bladelength'], blades, n_el, polars,polar_angle_pitch, omega,Uinf, rho, ds_flag)


    scale_force = 0.5*Uinf**2*rho  # dynamic-pressure scale [Pa] (unused)
    # Per element (rows) and azimuth (columns, deg) tables for the Excel output.
    df_blade_section_fn = pd.DataFrame(blade_section_fn, columns = theta)
    df_blade_section_ft = pd.DataFrame(blade_section_ft, columns = theta)
    df_blade_section_mp = pd.DataFrame(blade_section_mp, columns = theta)
    df_blade_section_alpha = pd.DataFrame(blade_section_alpha, columns = theta)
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


    # Excel workbook with the case summary, element geometry, pitch, inflow angle, Fn, Ft [N/m], Mp [N m/m] and
    # local Cp/Ct. NOTE: needs the 'simulations' folder; writing '.xls' requires an old pandas/xlwt.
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
        
        
        # Time series of discrete aerodynamic loads for the one-way coupled multibody model (Simcenter 3D Motion):
        # the rotor starts at rest, ramps up along a logistic curve and then rotates at constant speed; at each time
        # step the AC loads are interpolated at the current azimuth of blade 1 and blade 2 (theta - 180 deg).
        # NOTE: the loads are those of the single operating point computed above (lambda = 4) and are applied unscaled at
        # every time step, i.e. also at rest and during the rpm ramp.
        #Setting up simcenter - input files for aero loads
    # Setup time domain
    dt = 0.001  # time step of the load file [s]
    t_start = 0  # start time [s]
    delay = 5  # time at rest before the ramp starts [s]
    t_end = 30 + delay  # end time [s]
    time = np.arange(t_start, t_end, dt)  # time vector [s]

    t_ramp = 10  # duration of the rpm ramp [s]

    rpm_start = 0  # initial rotor speed [rpm]
    rpm_end = 205  # final rotor speed [rpm] (~ lambda = 4 at U_inf = 4 m/s, R = 0.75 m: 203.7 rpm)
    theta_start = 90  # initial azimuth of blade 1 [deg]

    # Rotational speed, azimuths and the 16 point loads per blade (lower blade points lb1..lb4, upper blade points
    # ub1..ub4, normal fn and tangential ft) for blade 1 and, with suffix _2, blade 2 [N].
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

    # Steepness of the logistic rpm ramp rpm(t) = rpm_start + (rpm_end - rpm_start)/(1 + exp(-k (t - delay - t_ramp/2))).
    # constants for S-growth logistics ramp / sigmoid curve to go between rpms.
    k = 1.5  # [1/s]

    for i, t in enumerate(time):
        if t < delay:
            rot_vel[i] = rpm_start
        elif delay <= t < (t_ramp + delay):
            x = t - delay
            x_0 = t_ramp / 2
            # rot_vel[i] = rpm_start + accel * x
            drpm = rpm_end - rpm_start
            rot_vel[i] = rpm_start + drpm / (1 + np.exp(-k * (x - x_0)))  # logistic ramp [rpm]
        else:
            rot_vel[i] = rpm_end

        omega[i] = rot_vel[i] * 2 * np.pi / 60  # rotor speed [rad/s]
        # Azimuth of blade 1 by integrating omega over time [deg], wrapped to 0..360; blade 2 lags by 180 deg.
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
        
        # Point loads [N]: AC force per unit span [N/m] of ONE selected AC element times the length of the blade segment
        # lumped at that load point (the load is not integrated over the segment). Element indices
        # 0, 23, 36, 49 (lower blade) and 139, 110, 97, 84 (upper blade) depend on the refinement in the geometry table;
        # 0.1625 m and 0.25 m are a quarter of the lower (0.5 m/sin 50 deg = 0.653 m) and upper (0.5 m/sin 30 deg = 1.0 m)
        # blade length of the lab-scale rotor. NOTE: np.interp does not wrap around 360 deg, so
        # azimuths outside the AC element centres take the end values.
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
        
        
        # Commented: constant test loads (one-way coupling check) and an alternative with blades 1/2 swapped.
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
    df= pd.DataFrame({'time (s)': time, 'theta (deg)': theta_1, 'rpm (rev/min)': rot_vel, 'lb1_fn (N)':lb1_fn, 'lb2_fn (N)':lb2_fn, 'lb3_fn (N)':lb3_fn, 'lb4_fn (N)':lb4_fn, 'lb1_ft (N)':lb1_ft, 'lb2_ft (N)':lb2_ft, 'lb3_ft (N)':lb3_ft, 'lb4_ft (N)':lb4_ft, 'ub1_fn (N)': ub1_fn, 'ub2_fn (N)': ub2_fn, 'ub3_fn (N)': ub3_fn, 'ub4_fn (N)': ub4_fn, 'ub1_ft (N)': ub1_ft, 'ub2_ft (N)':ub2_ft, 'ub3_ft (N)':ub3_ft, 'ub4_ft (N)':ub4_ft, 'lb1_fn_2 (N)':lb1_fn_2, 'lb2_fn_2 (N)':lb2_fn_2, 'lb3_fn_2 (N)':lb3_fn_2, 'lb4_fn_2 (N)':lb4_fn_2, 'lb1_ft_2 (N)':lb1_ft_2, 'lb2_ft_2 (N)':lb2_ft_2, 'lb3_ft_2 (N)':lb3_ft_2, 'lb4_ft_2 (N)':lb4_ft_2, 'ub1_fn_2 (N)': ub1_fn_2, 'ub2_fn_2 (N)': ub2_fn_2, 'ub3_fn_2 (N)': ub3_fn_2, 'ub4_fn_2 (N)': ub4_fn_2, 'ub1_ft_2 (N)': ub1_ft_2, 'ub2_ft_2 (N)':ub2_ft_2, 'ub3_ft_2 (N)':ub3_ft_2, 'ub4_ft_2 (N)':ub4_ft_2})

    # Write the load time series. NOTE: absolute, user-specific output folder; the file name ('250_rpm',
    # '33p5total') does not match the current settings (rpm_end = 205, 35 s).
    # write datafile
    #out_folder = os.getcwd() + '\\to_simcenter\\'
    out_folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\XROTOR Design\\XRotor_beam_elements\\Scaled_model_test\\motion\\'
    df.to_csv(out_folder + 'ac3D_0_pitch_250_rpm_ramp_10sec_33p5total.csv')

    return cp,ct, area, df

# Script: scaled (lab) X-Rotor at lambda = 4, U_inf = 4 m/s, two blades, zero pitch, static polars.
# NOTE: input files 'XRotor_scaled_blade_control_points.xls' and 'polars/NACA0021_Re1p5e7n6.xls' are not part
# of the repository; a 'figures' folder is required for the saved plot.
if __name__ == '__main__':
    
    #loading blade control points
    file_blade_shape = 'XRotor_scaled_blade_control_points.xls'
    blade_description = pd.read_excel(file_blade_shape)
    refinementinput = np.array(blade_description['Refinement'])  # elements per original section
    blade_data = vawt.define_geometry_blade_description(blade_description, refinement = refinementinput)  # per-element geometry dict
    
    # Static polar for all elements (straight-blade assumption). NOTE: the file name indicates Re = 1.5e7 (full-scale
    # X-Rotor polar), whereas the lab-scale rotor runs at Re_c ~ 8e4 (the 2D-AC x_rotor_main.py reads NACA0021_Re8p5e4n6.xls).
    # read polars
    polars=[]

    #For straight blade
    filename = 'polars/' + 'NACA0021_Re1p5e7n6.xls'
    #polars = pd.read_csv(filename)
    polars = (pd.read_excel(filename))
    
    #For tapered blade
    # for i,polarname in enumerate(blade_data['airfoil']):
    #     # print(polarname)
    #     filename = 'polars/'+polarname
    #     # polars.append(pd.read_csv(filename, skiprows=12, delim_whitespace=True, names=['alpha', 'cl', 'cd', 'CDp','CM','Top_Xtr','Bot_Xtr']))
    #     polars.append(pd.read_excel(filename))
    
    
    # Turbine and flow properties.
    #defining turbine properties
    blades = 2  # number of blades
    tsr = 4  # tip-speed ratio [-]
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
    n_elements = 36  # azimuthal elements of the AC
    # theta_1 = np.linspace(0,2*np.pi,n_elements)
    # pitch = np.deg2rad(10) * np.sin(theta_1 + np.pi/2)
    pitch = np.deg2rad(0)  # pitch of the top blades [rad] (see NOTE below)
    # Read in a polar
    cd = os.getcwd()
    max_radius = np.max(blade_data['radius_end'])  # tip radius R [m]
    print('Max Radius (m)', max_radius)
    
    #Run case
    omega = tsr*u_inf/max_radius  # rotor speed omega = lambda*U_inf/R [rad/s]
    
    # Pitch per section: BottomBlade -> 0, TopBlade -> 'pitch'. NOTE: actuator_cylinder adds this value to alpha in
    # DEGREES, while 'pitch' is defined with np.deg2rad (no effect for 0). Sign (same velocity triangle as the 2D code):
    # positive = larger upwind angle of attack = leading edge pitched towards the rotation axis.
    #setting pitch angle
    list_active_sections = ['BottomBlade','TopBlade']
    polar_angle = np.zeros([2,1])
    polar_angle[0,0] = 0
    polar_angle[1,0] = pitch
    polar_angle_pitch = vawt.set_pitch_angle_in_polar(blade_data['section'], list_active_sections, polar_angle, n_elements)
    
    
    folder = 'simulations'
    filecasename = folder + '/' + 'case_XRotor_Uinf_'+ str(u_inf)+ '_tsr_' + str(tsr*10) + '_pitch_' + str(pitch) + '.xls'  # output Excel file name
    
    # Run the case and print a summary (peak normal load at the upper-blade point ub1 of blade 1).
    cp, ct, area, df = calculate_solution_performance(filecasename, blade_data, blades, n_elements, polars,polar_angle_pitch, omega, u_inf, rho, ds_flag)
    print(filecasename)
    print('CP: ', cp)
    print('CT:', ct)
    print('Area:', area)
    print('Max F_normal:', np.amax(df['ub1_fn (N)']))
    print('Min F_normal:', np.amin(df['ub1_fn (N)']))

    # Commented: older two-load (fn, ft per blade) Simcenter input generation.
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

    # Figure: normal point load at lower-blade point lb1 of blade 1 vs time [N].
    fig, ax = plt.subplots()
    ax.plot(df['time (s)'], df['lb1_fn (N)'], 'k', label='Blade 1')
    #ax.plot(df['time (s)'], df['lb1_fn_2 (N)'], 'b--', label='Blade 2')
    ax.set_xlabel('Time [s]')
    ax.set_ylabel('Normal Force [N]')
    ax.tick_params(axis='both', labelsize=18)
    plt.tight_layout()
    ax.set_ylim([-2, 2])
    ax.legend(loc='upper center', ncol=2, fontsize=16)

    # Figure: normal point load at the upper-blade point ub1 for blades 1 and 2 vs azimuth [N];
    # saved to figures/Upper_tip_1vsTheta.png.
    fig, ax = plt.subplots()
    ax.plot(df['theta (deg)'], df['ub1_fn (N)'], 'k.', label = 'Blade 1')
    ax.plot(df['theta (deg)'], df['ub1_fn_2 (N)'], '.', label='Blade 2')
    ax.set_xlabel('Theta [deg]')
    ax.set_ylabel('Normal loads at Upper blade tips [N]')
    ax.tick_params(axis='both', labelsize=18)
    plt.tight_layout()
    ax.set_xlim([0, 360])
    ax.set_ylim([-5, 5])
   # plt.title('Normal Force at Upper blade tips [N]')
    ax.legend(loc='upper center', ncol=2, fontsize=16)
    fig.savefig("figures/Upper_tip_1vsTheta.png",dpi=100,  bbox_inches = 'tight',    pad_inches = 0, transparent = True)
    
    # fig, ax = plt.subplots()
    # ax.plot(df['theta (deg)'], df['ub1_fn_2 (N)'], 'k.')
    # #ax.plot(df['theta (deg)'], df['ub1_fn_2 (N)'], '.', label='Tip Blade 2')
    # ax.set_xlabel('Theta [deg]')
    # ax.set_ylabel('Blade 2')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.tight_layout()
    # ax.set_ylim([-5, 5])
    # plt.title('Normal Force at Upper blade tips [N]')
    # #ax.legend(loc='upper center', ncol=2, fontsize=16)
    # fig.savefig("figures/Upper_tip_2vsTheta.png",dpi=100,  bbox_inches = 'tight',    pad_inches = 0, transparent = True)
    # ax.plot(ac_data['theta'], ac_data['fn'], 'k', label='$F_n$')
    # ax.plot(ac_data['theta'], ac_data['ft'], 'b--', label='$F_t$')
    # ax.set_xlabel('$\\theta$ [deg]')
    # ax.set_ylabel('Force [N]')
    # ax.set_xticks([0, 45, 90, 135, 180, 225, 270, 315, 360])
    # ax.set_xlim([0, 360])
    # ax.tick_params(axis='both', labelsize=18)
    # plt.tight_layout()
    # ax.legend(fontsize=16)

    # Figure: rotor speed ramp [rpm] vs time.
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