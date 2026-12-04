# plot_simcenter_motion_files.py - plots Simcenter (structural/motion) results of the scaled (lab-scale, D = 1.5 m)
# X-Rotor loaded with the 2D actuator-cylinder blade loads produced by x_rotor_main.py (one-way aero -> structure
# coupling, XROTOR project work).
# Not linked to a publication (exploratory / internal analysis).
#
# Active part: deflection [mm] of the upper-blade tip of blade 1 and blade 2 over one revolution, for
# lambda = 3, 4, 5 (rotor speeds 154, 205, 256 rpm), saved as figures/deformation_TSR_3.eps, _4.eps, _5.eps.
# Commented-out blocks: bearing forces, torque, rpm ramp to 400 rpm, tower-mode displacement, constant/no-load
# comparisons.
# Inputs: Simcenter CSV exports deformation_upper_b{1,2}_tip_ac_load_tsr{3,4,5}.csv (15 header lines, columns
# time [s] and value) in a hard-coded absolute Windows/OneDrive folder ('folder' below); adapt before running.
# Output folder 'figures' must exist. Run: python plot_simcenter_motion_files.py.
import matplotlib.pyplot as plt
# NOTE: unused import (sympy.true); kept.
from sympy import true
#plt.style.use('ggplot')
import pandas as pd
import numpy as np


# main(): reads the Simcenter exports, converts time to azimuth and plots the tip deflections. No inputs/outputs.
def main():
    # TU Delft house-style colours.
    cyan = '#00A6D6'
    dark_blue = '#0066a2'
    light_blue = '#82d7c6'
    green = '#00a390'
    light_green = '#99d28c'
    red = '#c3312f'
    orange = '#eb7245'
    yellow = '#f1be3e'
    
    # NOTE: hard-coded absolute input folder of the Simcenter output files.
    folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\XROTOR Design\\XRotor_beam_elements\\Scaled_model_test\\motion\\output\\'
    # rigid = pd.read_csv(folder + 'fx_bearings_rigid.csv', skiprows=15, names=['time', 'fx'])
    # rigid.loc[:, 'fy'] = pd.read_csv(folder + 'fy_bearings_rigid.csv', skiprows=15, usecols=[1], names=['fy'])
    # rigid.loc[:, 'torque'] = pd.read_csv(folder + 'torque_z_rigid.csv', skiprows=15, usecols=[1], names=['torque'])

    # springs = pd.read_csv(folder + 'fx_bearings_rigid_springs.csv', skiprows=15, names=['time', 'fx'])
    # springs.loc[:, 'fy'] = pd.read_csv(folder + 'fy_bearings_rigid_springs.csv', skiprows=15, usecols=[1], names=['fy'])
    # springs.loc[:, 'torque'] = pd.read_csv(folder + 'torque_z_rigid_springs.csv', skiprows=15, usecols=[1], names=['torque'])

    #flex = pd.read_csv(folder + 'fx_bearing_top_flex.csv', skiprows=15, names=['time', 'fx_top'])
    # flex.loc[:, 'fx_bottom'] = pd.read_csv(folder + 'fx_bearing_bottom_flex.csv', skiprows=15, usecols=[1], names=['fx_bottom'])
    # flex.loc[:, 'fy_top'] = pd.read_csv(folder + 'fy_bearing_top_flex.csv', skiprows=15, usecols=[1], names=['fy_top'])
    # flex.loc[:, 'fy_bottom'] = pd.read_csv(folder + 'fy_bearing_bottom_flex.csv', skiprows=15, usecols=[1], names=['fy_bottom'])
    # flex.loc[:, 'torque'] = pd.read_csv(folder + 'torque_z_flex.csv', skiprows=15, usecols=[1], names=['torque'])

    # flex.loc[:, 'fx'] = flex.loc[:, 'fx_bottom'] + flex.loc[:, 'fx_top']
    # flex.loc[:, 'fy'] = flex.loc[:, 'fy_bottom'] + flex.loc[:, 'fy_top']
    # Tip deflection time series [mm] of upper blade 1 (d_ac_<rpm>) and blade 2 (d_ac_b2_<rpm>) under AC aerodynamic
    # loads; flex0: lambda = 3 (154 rpm), flex1: lambda = 4 (205 rpm), flex2: lambda = 5 (256 rpm).
    flex0= pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_tsr3.csv', skiprows=15, names=['time0', 'd_ac_154'])
    flex0.loc[:, 'd_ac_b2_154'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_tsr3.csv', skiprows=15, usecols = [1], names=['d_ac_b2_154'])

    flex1 = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_tsr4.csv', skiprows=15, names=['time1','d_ac_205'])
    flex1.loc[:, 'd_ac_b2_205']  = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_tsr4.csv', skiprows=15, usecols = [1], names=['d_ac_b2_205'])
    # flex.loc[:, 'd_no_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_no_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_no_205'])
    # flex.loc[:, 'd_no_b2_205'] = pd.read_csv(folder + 'deformation_upper_b2_tip_no_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_no_b2_205'])
    # flex.loc[:, 'd_const_b1_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_const_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_const_b1_205'])
    # flex.loc[:, 'd_const_b2_205'] = pd.read_csv(folder + 'deformation_upper_b2_tip_const_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_const_b2_205'])
    # flex.loc[:, 'd_ac_235'] = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_235rpm.csv', skiprows=15, usecols=[1], names=['d_ac_235'])
    # flex.loc[:, 'd_no_235'] = pd.read_csv(folder + 'deformation_upper_b1_tip_no_load_235rpm.csv', skiprows=15, usecols=[1], names=['d_no_235'])
  #  flex.loc[:, 'd_const_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_const_load_235rpm.csv', skiprows=15, usecols=[1], names=['fn_ub1'])

    # flex.loc[:, 'd_ac_230'] = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_230rpm.csv', skiprows=15, usecols=[1], names=['d_ac_230'])
    # flex.loc[:, 'd_ac_b2_230'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_230rpm.csv', skiprows=15, usecols=[1], names=['d_ac_b2_230'])
    
    flex2 = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_tsr5.csv', skiprows=15, names=['time2', 'd_ac_256'])
    flex2.loc[:, 'd_ac_b2_256'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_tsr5.csv', skiprows=15, usecols = [1], names=['d_ac_b2_256'])

    # Time -> rotation angle [deg] used as azimuth axis: theta = (t - t0) * rpm / 60 * 360, with t0 [s] a hand-picked
    # instant near the end of the simulated time series (steady rpm) so that one revolution maps onto 0..360 deg.
    # Whether theta = 0 coincides with blade 1 at zero azimuth depends on the choice of t0 (not checked in the code).
    # NOTE: for flex2 the result is stored in a new column 'time3' (time2 is kept in seconds).
    flex0['time0'] = (flex0['time0'] -29.505)*154/60*360
    flex1['time1'] = (flex1['time1'] -29.650)*205/60*360
    #flex['time2'] = (flex['time'] -28.97)*230/60*360
    flex2['time3'] = (flex2['time2'] -29.727)*256/60*360
    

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
    
    # fig, ax = plt.subplots()
    # ax.plot(flex['time'], flex['d_ac_205'], cyan, label = 'Aero Load')
    # ax.plot(flex['time'], flex['d_const_b1_205'], red, label = 'Constant Load')
    # ax.plot(flex['time'], flex['d_no_205'], 'k--', label = 'No Load')
    # ax.set_xlabel('Time (s)')
    # ax.set_xlim([29,31])
    # ax.set_ylim([45, 60])
    # ax.set_ylabel('Deformation [$mm$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.title('Tip Deformation of Upper Blade 1 at 205rpm')
    # plt.tight_layout()
    # ax.legend(ncol=2, fontsize=16)
    
    # fig, ax = plt.subplots()
    # ax.plot(flex['time'], flex['d_const_b1_205'], 'k')
    # ax.plot(flex['time'], flex['d_const_b2_205'], dark_blue)
    # ax.set_xlabel('Time (s)')
    # ax.set_xlim([29,31])
    # ax.set_ylim([45, 56])
    # ax.set_ylabel('Deformation [$mm$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.title('Constant load tip Deformation of Upper Blades')
    # plt.tight_layout()
    # ax.legend(ncol=2, fontsize=16)

    # Tip deflection of blades 1 and 2 versus azimuth, one figure per tip-speed ratio (y-limits tuned per case).
    fig, ax = plt.subplots()
    ax.plot(flex0['time0'], flex0['d_ac_154'], red, label = 'Blade 1', linewidth = 2)
    ax.plot(flex0['time0'], flex0['d_ac_b2_154'], cyan, label = 'Blade 2', linewidth = 2)
    ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    ax.set_xlim([0, 360])
    ax.set_ylim([28, 33])
    ax.set_ylabel('Deflection at blade tip [$mm$]', fontsize = 18)
    ax.tick_params(axis='both', labelsize=18)
    plt.xticks(np.arange(0,361, 90))
    plt.title(r'$\lambda = 3$', fontsize = 22)
    plt.tight_layout()
    plt.grid(linestyle = '--', alpha = 0.25)
    ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
    fig.savefig("figures/deformation_TSR_3.eps", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'eps', transparent = True)
    
    fig, ax = plt.subplots()
    ax.plot(flex1['time1'], flex1['d_ac_205'], red, label = 'Blade 1', linewidth = 2)
    ax.plot(flex1['time1'], flex1['d_ac_b2_205'], cyan, label = 'Blade 2', linewidth = 2)
    ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    ax.set_xlim([0, 360])
    ax.set_ylim([50, 58])
    #ax.set_ylabel('Deflection at blade tip [$mm$]', fontsize = 18)
    ax.tick_params(axis='both', labelsize=18)
    plt.xticks(np.arange(0,361, 90))
    plt.title(r'$\lambda = 4$', fontsize = 22)
    plt.tight_layout()
    plt.grid(linestyle = '--', alpha = 0.25)
    ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
    fig.savefig("figures/deformation_TSR_4.eps", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'eps', transparent = True)
    
    fig, ax = plt.subplots()
    ax.plot(flex2['time3'], flex2['d_ac_256'], red, label = 'Blade 1', linewidth = 2)
    ax.plot(flex2['time3'], flex2['d_ac_b2_256'], cyan, label = 'Blade 2', linewidth = 2)
    ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    ax.set_xlim([0, 360])
    ax.set_ylim([82, 92])
   # ax.set_ylabel('Deflection at blade tip [$mm$]', fontsize = 18)
    ax.tick_params(axis='both', labelsize=18)
    plt.xticks(np.arange(0,361, 90))
    plt.title(r'$\lambda = 5$', fontsize = 22)
    plt.tight_layout()
    plt.grid(linestyle = '--', alpha = 0.25)
    ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
    fig.savefig("figures/deformation_TSR_5.eps", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'eps', transparent = True)
    
    # fig, ax = plt.subplots()
    # ax.plot(flex['time'], flex['d_no_205'], 'k', label = 'Blade 1')
    # ax.plot(flex['time'], flex['d_no_b2_205'], dark_blue, label = 'Blade 2')
    # ax.set_xlabel('Time (s)')
    # ax.set_xlim([29,31])
    # ax.set_ylim([54, 56])
    # ax.set_ylabel('Deformation [$mm$]')
    # ax.tick_params(axis='both', labelsize=18)
    # plt.title('No load tip Deformation of Upper Blades')
    # plt.tight_layout()
    # ax.legend(loc='upper center', ncol=2, fontsize=16)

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
