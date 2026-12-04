# plot_simcenter_motion_files.py - plots results of the Simcenter 3D Motion (flexible multibody) model of the
# scaled X-Rotor that was driven by the actuator-cylinder load time series written by x_rotor_main.py.
#
# Reads CSV exports (bearing forces, torque, upper-blade tip deformations for AC / constant / no load at 205 and
# 235 rpm) from a hard-coded user-specific folder ('XROTOR Design/XRotor_beam_elements/Scaled_model_test/motion/
# output'), and plots the tip deformations. Context: internal aero-elastic check of the lab-scale X-Rotor;
# working plots. Not linked to a publication (exploratory / internal analysis). Writes figures/Tip_deflections_coupled.png ('figures' folder
# required). Same purpose as the file of the same name in 'Actuator Cylinder - XROTOR - Adhyanth' (which reads
# different, TSR-labelled files). Run: python plot_simcenter_motion_files.py.
import matplotlib.pyplot as plt
plt.style.use('ggplot')
import pandas as pd


# Read the Simcenter output CSVs, convert time to azimuth and plot upper-blade tip deformations.
def main():
    # TU Delft house colours.
    cyan = '#00A6D6'
    dark_blue = '#0066a2'
    light_blue = '#82d7c6'
    green = '#00a390'
    light_green = '#99d28c'
    red = '#c3312f'
    orange = '#eb7245'
    yellow = '#f1be3e'
    
    # NOTE: absolute, user-specific input folder (Simcenter 3D Motion output of the scaled X-Rotor model).
    folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\XROTOR Design\\XRotor_beam_elements\\Scaled_model_test\\motion\\output\\'
    # Commented: rigid-body and rigid-with-springs results.
    # rigid = pd.read_csv(folder + 'fx_bearings_rigid.csv', skiprows=15, names=['time', 'fx'])
    # rigid.loc[:, 'fy'] = pd.read_csv(folder + 'fy_bearings_rigid.csv', skiprows=15, usecols=[1], names=['fy'])
    # rigid.loc[:, 'torque'] = pd.read_csv(folder + 'torque_z_rigid.csv', skiprows=15, usecols=[1], names=['torque'])

    # springs = pd.read_csv(folder + 'fx_bearings_rigid_springs.csv', skiprows=15, names=['time', 'fx'])
    # springs.loc[:, 'fy'] = pd.read_csv(folder + 'fy_bearings_rigid_springs.csv', skiprows=15, usecols=[1], names=['fy'])
    # springs.loc[:, 'torque'] = pd.read_csv(folder + 'torque_z_rigid_springs.csv', skiprows=15, usecols=[1], names=['torque'])

    # Flexible-model results. Each Simcenter CSV has 15 header lines and columns (time [s], value); the bearing
    # forces of the top and bottom bearings [N] and the rotor torque about z [N m] are collected in one DataFrame.
    flex = pd.read_csv(folder + 'fx_bearing_top_flex.csv', skiprows=15, names=['time', 'fx_top'])
    flex.loc[:, 'fx_bottom'] = pd.read_csv(folder + 'fx_bearing_bottom_flex.csv', skiprows=15, usecols=[1], names=['fx_bottom'])
    flex.loc[:, 'fy_top'] = pd.read_csv(folder + 'fy_bearing_top_flex.csv', skiprows=15, usecols=[1], names=['fy_top'])
    flex.loc[:, 'fy_bottom'] = pd.read_csv(folder + 'fy_bearing_bottom_flex.csv', skiprows=15, usecols=[1], names=['fy_bottom'])
    flex.loc[:, 'torque'] = pd.read_csv(folder + 'torque_z_flex.csv', skiprows=15, usecols=[1], names=['torque'])

    # Total bearing force (top + bottom) in x and y of the Simcenter model frame [N].
    flex.loc[:, 'fx'] = flex.loc[:, 'fx_bottom'] + flex.loc[:, 'fx_top']  # sum of top and bottom bearing force in x [N]
    flex.loc[:, 'fy'] = flex.loc[:, 'fy_bottom'] + flex.loc[:, 'fy_top']  # sum of top and bottom bearing force in y [N]

    # Tip deformation of the upper blades [mm] (blade 1, blade 2) at 205 rpm for three load cases: AC aerodynamic
    # loads ('ac', from x_rotor_main.py), no aerodynamic load ('no') and a constant load
    # ('const'); plus blade 1 at 235 rpm (ac / no load). Rows are assumed to share the same time vector.
    flex.loc[:, 'd_ac_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_ac_205'])
    flex.loc[:, 'd_ac_b2_205'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_ac_b2_205'])
    flex.loc[:, 'd_no_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_no_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_no_205'])
    flex.loc[:, 'd_no_b2_205'] = pd.read_csv(folder + 'deformation_upper_b2_tip_no_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_no_b2_205'])
    flex.loc[:, 'd_const_b1_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_const_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_const_b1_205'])
    flex.loc[:, 'd_const_b2_205'] = pd.read_csv(folder + 'deformation_upper_b2_tip_const_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_const_b2_205'])
    flex.loc[:, 'd_ac_235'] = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_235rpm.csv', skiprows=15, usecols=[1], names=['d_ac_235'])
    flex.loc[:, 'd_no_235'] = pd.read_csv(folder + 'deformation_upper_b1_tip_no_load_235rpm.csv', skiprows=15, usecols=[1], names=['d_no_235'])
  #  flex.loc[:, 'd_const_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_const_load_235rpm.csv', skiprows=15, usecols=[1], names=['fn_ub1'])
    
    # Convert time to azimuth [deg] from t0 = 26.024 s at 205 rpm: theta = (t - t0)*(205/60)/2*360.
    # NOTE: the factor 1/2 and the choice of t0 are not documented. After this line the column 'time' holds azimuth,
    # although the later plots label it 'Time (s)' and use xlim 29..31.
    flex['time'] = (flex['time'] - 26.024)*(205/60)/2*360
    

    # Commented: ramp-to-400-rpm run (bearing forces, rpm, torque, tower mode 22).
    # flex_ramp = pd.read_csv(folder + 'ramp_to_400_fx_bearing_top_flex.csv', skiprows=15, names=['time', 'fx_top'])
    # flex_ramp.loc[:, 'fx_bottom'] = pd.read_csv(folder + 'ramp_to_400_fx_bearing_bottom_flex.csv', skiprows=15,
    #                                             usecols=[1], names=['fx_bottom'])
    # flex_ramp.loc[:, 'fy_bottom'] = pd.read_csv(folder + 'ramp_to_400_fy_bearing_bottom_flex.csv', skiprows=15,
    #                                             usecols=[1], names=['fy_bottom'])
    # flex_ramp.loc[:, 'fy_top'] = pd.read_csv(folder + 'ramp_to_400_fy_bearing_top_flex.csv', skiprows=15,
    #                                             usecols=[1], names=['fy_top'])
    # flex_ramp.loc[:, 'fx'] = flex_ramp.loc[:, 'fx_bottom'] + flex_ramp.loc[:, 'fx_top']
    # flex_ramp.loc[:, 'fy'] = flex_ramp.loc[:, 'fy_bottom'] + flex_ramp.loc[:, 'fy_top']
    # flex_ramp.loc[:, 'rpm'] = pd.read_csv(folder + 'ramp_to_400_rpm.csv', skiprows=15, usecols=[1], names=['rpm'])
    # flex_ramp.loc[:, 'torque'] = pd.read_csv(folder + 'ramp_to_400_torque_z_flex.csv', skiprows=15, usecols=[1],
    #                                          names=['torque'])
    # flex_ramp.loc[:, 'mode_22'] = pd.read_csv(folder + 'ramp_to_400_mode22_tower_displacement_flex.csv', skiprows=15, usecols=[1],
    #                                          names=['mode_22'])

    # Commented plots of bearing forces, torque and blade deformations.
    # fig, ax = plt.subplots()
    # ax.plot(flex['time'], flex['fx'], 'k', label='Force_x')
    # #ax.plot(rigid['time'], rigid['fx'], 'b--', label='Rigid')
    # ax.set_xlabel('Rotor rotations')
    # ax.set_xlim([29,31])
    # ax.set_ylim([-20, 20])
    # ax.set_ylabel('Force X [$N$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.title('Rotor Bearing Force in X direction at 205rpm')
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)

    # fig, ax = plt.subplots()
    # ax.plot(flex['time'], flex['fy'], 'k', label='Force_Y')
    # #ax.plot(rigid['time'], rigid['fy'], 'b--', label='Rigid')
    # ax.set_xlabel('Rotor rotations')
    # ax.set_xlim([29,31])
    # ax.set_ylim([-20, 20])
    # ax.set_ylabel('Force Y [$N$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.title('Rotor Bearing Force in Y direction at 205rpm')
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)

    # fig, ax = plt.subplots()
    # ax.plot(flex['time'], flex['torque'], 'k', label='Flexible')
    # #ax.plot(rigid['time'], rigid['torque'], 'b--', label='Rigid')
    # ax.set_xlabel('Rotor rotations')
    # ax.set_xlim([2,5])
    # ax.set_ylim([-500, 500])
    # ax.set_ylabel('Torque [$Nm$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)

    # fig, ax = plt.subplots()
    # ax.plot(flex['time'], flex['dx_b1'], 'k')
    # ax.set_xlabel('Rotor rotations')
    # ax.set_xlim([2,5])
    # ax.set_ylim([46, 55])
    # ax.set_ylabel('Deformation [$mm$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.title('Max Deformation of Upper Blades at 205rpm')
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)
    
    # fig, ax = plt.subplots()
    # ax.plot(flex['time'], flex['dx_b2'], 'k')
    # ax.set_xlabel('Rotor rotations')
    # ax.set_xlim([2,5])
    # ax.set_ylim([7, 10])
    # ax.set_ylabel('Deformation [$mm$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.title('Max Deformation of Lower Blades at 205rpm')
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)
    
    # Figure: upper-blade tip deformation of blades 1 and 2 under AC loads vs the converted azimuth, 0..360 (title: one
    # cycle, TSR 4). With the factor 1/2 in the conversion above, this window spans 0.585 s = two revolutions at 205 rpm;
    # saved to figures/Tip_deflections_coupled.png (working plot, not a paper figure).
    fig, ax = plt.subplots()
    ax.plot(flex['time'], flex['d_ac_205'], 'k', linewidth = 3, label = 'Blade 1')
    #ax.plot(flex['time'], flex['d_const_b1_205'], red, label = 'Constant Load')
    ax.plot(flex['time'], flex['d_ac_b2_205'], '--', linewidth = 3, label = 'Blade 2')
    ax.set_xlabel('Azimuth [deg]')
    ax.set_xlim([0,360])
    ax.set_ylim([50, 57])
    ax.set_ylabel('Deformation[$mm$]')
    ax.tick_params(axis='both', labelsize=18)
    plt.title('Upper Blades tip deformations for one cycle - TSR 4')
    plt.tight_layout()
    ax.legend(loc='upper center', ncol=2, fontsize=11)
    fig.savefig("figures/Tip_deflections_coupled.png",dpi=100,  bbox_inches = 'tight',    pad_inches = 0, transparent = True)
    
    # Figure: tip deformation with constant load (x axis holds azimuth, see NOTE above).
    fig, ax = plt.subplots()
    ax.plot(flex['time'], flex['d_const_b1_205'], 'k')
    ax.plot(flex['time'], flex['d_const_b2_205'], dark_blue)
    ax.set_xlabel('Time (s)')
    ax.set_xlim([29,31])
    ax.set_ylim([45, 56])
    ax.set_ylabel('Deformation [$mm$]')
    ax.tick_params(axis='both', labelsize=18)
    plt.title('Constant load tip Deformation of Upper Blades')
    plt.tight_layout()
    ax.legend(loc='upper center', ncol=2, fontsize=16)
    
    
    # Figure: tip deformation with AC loads, blades 1 and 2.
    fig, ax = plt.subplots()
    ax.plot(flex['time'], flex['d_ac_205'], 'k')
    ax.plot(flex['time'], flex['d_ac_b2_205'], dark_blue)
    ax.set_xlabel('Time (s)')
    ax.set_xlim([29,31])
    ax.set_ylim([50, 59])
    ax.set_ylabel('Deformation [$mm$]')
    ax.tick_params(axis='both', labelsize=18)
    plt.title('Aerodynamic load tip Deformation of Upper Blades')
    plt.tight_layout()
    ax.legend(loc='upper center', ncol=2, fontsize=16)
    
    # Figure: tip deformation without aerodynamic load, blades 1 and 2.
    fig, ax = plt.subplots()
    ax.plot(flex['time'], flex['d_no_205'], 'k', label = 'Blade 1')
    ax.plot(flex['time'], flex['d_no_b2_205'], dark_blue, label = 'Blade 2')
    ax.set_xlabel('Time (s)')
    ax.set_xlim([29,31])
    ax.set_ylim([54, 56])
    ax.set_ylabel('Deformation [$mm$]')
    ax.tick_params(axis='both', labelsize=18)
    plt.title('No load tip Deformation of Upper Blades')
    plt.tight_layout()
    ax.legend(loc='upper center', ncol=2, fontsize=16)

    # Commented: ramp-run plots.
    # fig, ax = plt.subplots()
    # #ax.plot(flex_ramp['time'], flex_ramp['rpm'], 'k')
    # ax.set_xlabel('Time [s]')
    # ax.set_xlim([3.5, 13.5])
    # ax.set_ylim([0, 400])
    # ax.set_ylabel('Rotational Speed [rpm]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.tight_layout()
    # # ax.legend(loc='upper center', ncol=2, fontsize=16)

    # fig, ax = plt.subplots()
    # ax.plot(flex_ramp['rpm'], flex_ramp['fx'], 'k', label='$F_x$')
    # ax.set_xlabel('Rotational Speed [rpm]')
    # ax.set_xlim([30, 400])
    # ax.set_ylim([-100, 100])
    # ax.set_ylabel('Bearing Force $F_x$ [$N$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)

    # fig, ax = plt.subplots()
    # ax.plot(flex_ramp['rpm'], flex_ramp['fy'], 'k', label='$F_y$')
    # ax.set_xlabel('Rotational Speed [rpm]')
    # ax.set_xlim([30, 400])
    # ax.set_ylim([-100, 100])
    # ax.set_ylabel('Bearing Force $F_y$ [$N$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)

    # fig, ax = plt.subplots()
    # ax.plot(flex_ramp['rpm'], flex_ramp['mode_22'], 'k', label='Tower Bending Mode')
    # ax.set_xlabel('Rotational Speed [rpm]')
    # ax.set_xlim([30, 400])
    # ax.set_ylim([-.4, .4])
    # ax.set_ylabel('Modal Displacement [-]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)

    plt.show()


if __name__ == '__main__':
    main()
