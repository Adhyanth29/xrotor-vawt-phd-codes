# plot_simcenter_motion_files_flexbile_CB.py - variant of plot_simcenter_motion_files.py for Simcenter
# (structural/motion) results of the scaled (lab-scale, D = 1.5 m) X-Rotor with different cross-beam (CB) / tower
# stiffness settings, loaded with the 2D actuator-cylinder blade loads from x_rotor_main.py (XROTOR project work).
# Not linked to a publication (exploratory / internal analysis).
#
# Despite the file name, the active input block is the one marked 'For rigid cross beam'; the 'For flexible cross
# beam' block is commented out. The only active figure is the upper-blade tip deflection of blades 1 and 2 at
# lambda = 4 (205 rpm) from the NO-LOAD files (deformation_upper_b{1,2}_tip_no_load_tsr4.csv), saved as
# figures/deformation__no_load_TSR_4.png. Commented-out blocks: stiff-CB / stiff-CB+tower / stiff-CB upper-lower
# blade cases at lambda = 3, FFT spectra of tip deflection and of the aerodynamic loads, bearing forces, rpm ramp.
# Inputs: Simcenter CSV exports (15 header lines; columns time [s], value) and Aero_loads.csv (time, normal and
# tangential aerodynamic load) in a hard-coded absolute Windows/OneDrive folder; all files read below must exist
# even if their plots are commented out. Output folder 'figures' must exist.
import matplotlib.pyplot as plt
# NOTE: unused import (sympy.true); kept.
from sympy import true
#plt.style.use('ggplot')
import pandas as pd
import numpy as np


# main(): reads the Simcenter exports, converts time to azimuth and plots tip deflections. No inputs/outputs.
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
    
    #### For rigid cross beam
    # Tip deflections [mm] of upper blades 1 and 2: flex0 = AC load at lambda = 3 (154 rpm); flex1 = NO-LOAD case at
    # lambda = 4 (205 rpm; columns still named d_ac_*); flex2 = AC load at lambda = 5 (256 rpm).
    flex0= pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_tsr3.csv', skiprows=15, names=['time0', 'd_ac_154'])
    flex0.loc[:, 'd_ac_b2_154'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_tsr3.csv', skiprows=15, usecols = [1], names=['d_ac_b2_154'])

    flex1 = pd.read_csv(folder + 'deformation_upper_b1_tip_no_load_tsr4.csv', skiprows=15, names=['time1','d_ac_205'])
    flex1.loc[:, 'd_ac_b2_205']  = pd.read_csv(folder + 'deformation_upper_b2_tip_no_load_tsr4.csv', skiprows=15, usecols = [1], names=['d_ac_b2_205'])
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

    # Aerodynamic load time series fed to Simcenter (time [s], normal and tangential load; units as exported).
    aero =  pd.read_csv(folder + 'Aero_loads.csv', skiprows = 1, names=['time', 'aero_loads_normal', 'aero_loads_tangential'])
    
    # lambda = 3 cases with modified stiffness: flex3 stiff cross beam, flex4 stiff cross beam + tower, flex5 stiff
    # cross beam with upper/lower blade variant ('ublb', blade 1 only), flex6 no-load with stiff cross beam + tower
    # (file name spelled 'siffCBtower').
    flex3= pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_stiffCB_tsr3.csv', skiprows=15, names=['time0', 'd_ac_154'])
    flex3.loc[:, 'd_ac_b2_154'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_stiffCB_tsr3.csv', skiprows=15, usecols = [1], names=['d_ac_b2_154'])
    
    flex4= pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_stiffCBtower_tsr3.csv', skiprows=15, names=['time0', 'd_ac_154'])
    flex4.loc[:, 'd_ac_b2_154'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_stiffCBtower_tsr3.csv', skiprows=15, usecols = [1], names=['d_ac_b2_154'])
    
    flex5= pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_stiffCBB_ublb_tsr3.csv', skiprows=15, names=['time0', 'd_ac_154'])
    #flex5.loc[:, 'd_ac_b2_154'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_stiffCB_tsr3.csv', skiprows=15, usecols = [1], names=['d_ac_b2_154'])
    flex6= pd.read_csv(folder + 'deformation_upper_b1_tip_no_load_siffCBtower_tsr3.csv', skiprows=15, names=['time0', 'd_ac_154'])
    
    
    
    
    
    
    
    #### For flexible cross beam
  #   flex0= pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_flex_CB_tsr3.csv', skiprows=15, names=['time0', 'd_ac_154'])
  #   flex0.loc[:, 'd_ac_b2_154'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_flex_CB_tsr3.csv', skiprows=15, usecols = [1], names=['d_ac_b2_154'])

  #   flex1 = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_flex_CB_tsr4.csv', skiprows=15, names=['time1','d_ac_205'])
  #   flex1.loc[:, 'd_ac_b2_205']  = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_flex_CB_tsr4.csv', skiprows=15, usecols = [1], names=['d_ac_b2_205'])
  #   # flex.loc[:, 'd_no_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_no_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_no_205'])
  #   # flex.loc[:, 'd_no_b2_205'] = pd.read_csv(folder + 'deformation_upper_b2_tip_no_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_no_b2_205'])
  #   # flex.loc[:, 'd_const_b1_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_const_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_const_b1_205'])
  #   # flex.loc[:, 'd_const_b2_205'] = pd.read_csv(folder + 'deformation_upper_b2_tip_const_load_205rpm.csv', skiprows=15, usecols=[1], names=['d_const_b2_205'])
  #   # flex.loc[:, 'd_ac_235'] = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_235rpm.csv', skiprows=15, usecols=[1], names=['d_ac_235'])
  #   # flex.loc[:, 'd_no_235'] = pd.read_csv(folder + 'deformation_upper_b1_tip_no_load_235rpm.csv', skiprows=15, usecols=[1], names=['d_no_235'])
  # #  flex.loc[:, 'd_const_205'] = pd.read_csv(folder + 'deformation_upper_b1_tip_const_load_235rpm.csv', skiprows=15, usecols=[1], names=['fn_ub1'])

  #   # flex.loc[:, 'd_ac_230'] = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_230rpm.csv', skiprows=15, usecols=[1], names=['d_ac_230'])
  #   # flex.loc[:, 'd_ac_b2_230'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_230rpm.csv', skiprows=15, usecols=[1], names=['d_ac_b2_230'])
    
  #   flex2 = pd.read_csv(folder + 'deformation_upper_b1_tip_ac_load_flex_CB_tsr5.csv', skiprows=15, names=['time2', 'd_ac_256'])
  #   flex2.loc[:, 'd_ac_b2_256'] = pd.read_csv(folder + 'deformation_upper_b2_tip_ac_load_flex_CB_tsr5.csv', skiprows=15, usecols = [1], names=['d_ac_b2_256'])

    # Time -> rotation angle [deg] used as azimuth axis: theta = (t - t0) * rpm / 60 * 360, with hand-picked t0 [s] per
    # rpm near the end of the run (whether theta = 0 is blade 1 at zero azimuth depends on t0). Aero_loads time is only
    # shifted (kept in seconds).
    flex0['time0'] = (flex0['time0'] -29.505)*154/60*360
    flex1['time1'] = (flex1['time1'] -29.650)*205/60*360
    #flex['time2'] = (flex['time'] -28.97)*230/60*360
    flex2['time3'] = (flex2['time2'] -29.727)*256/60*360
    aero['time'] = (aero['time'] -29.505)#*154/60*360
    flex3['time0'] = (flex3['time0'] -29.505)*154/60*360
    flex4['time0'] = (flex4['time0'] -29.505)*154/60*360
    flex5['time0'] = (flex5['time0'] -29.505)*154/60*360
    flex6['time0'] = (flex6['time0'] -29.505)*154/60*360
    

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

    # fig, ax = plt.subplots()
    # ax.plot(flex0['time0'], flex0['d_ac_154'], red, linewidth = 2)
    # #ax.plot(flex0['time0'], flex0['d_ac_b2_154'], cyan, label = 'Blade 2', linewidth = 2)
    # ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    # ax.set_xlim([0, 360])
    # ax.set_ylim([28, 33])
    # ax.set_ylabel('Deflection at blade tip for Blade 1 [$mm$]', fontsize = 18)
    # ax.tick_params(axis='both', labelsize=18)
    # plt.xticks(np.arange(0,361, 90))
    # plt.title(r'$\lambda = 3$', fontsize = 22)
    # plt.tight_layout()
    # plt.grid(linestyle = '--', alpha = 0.25)
    # ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
    # fig.savefig("figures/deformation_TSR_3.png", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'png', transparent = False)
    
    # Active figure: tip deflection of blades 1 and 2 versus azimuth, lambda = 4, no-load case.
    # NOTE: x-limits are set to [0, 1] deg (and ticks every 90 deg), so only the first degree of azimuth is visible;
    # probably a leftover - use [0, 360] to see a full revolution.
    fig, ax = plt.subplots()
    ax.plot(flex1['time1'], flex1['d_ac_b2_205'], cyan, label = 'Blade 2', linewidth = 2)
    ax.plot(flex1['time1'], flex1['d_ac_205'], red, label = 'Blade 1', linewidth = 2)
    # ax.plot(flex1['time1'], flex1['d_ac_b2_205'], cyan, label = 'Blade 2', linewidth = 2)
    ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    ax.set_xlim([0, 1])
    ax.set_ylim([50, 58])
    ax.set_ylabel('Deflection at blade tip [$mm$]', fontsize = 18)
    ax.tick_params(axis='both', labelsize=18)
    plt.xticks(np.arange(0,361, 90))
    plt.title(r'$\lambda = 4$', fontsize = 22)
    plt.tight_layout()
    plt.grid(linestyle = '--', alpha = 0.25)
    ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
    fig.savefig("figures/deformation__no_load_TSR_4.png", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'png', transparent = False)
    
  #   fig, ax = plt.subplots()
  #   ax.plot(flex2['time3'], flex2['d_ac_256'], red, linewidth = 2)
  #   #ax.plot(flex2['time3'], flex2['d_ac_b2_256'], cyan, label = 'Blade 2', linewidth = 2)
  #   ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
  #   ax.set_xlim([0, 360])
  #   ax.set_ylim([82, 92])
  #  # ax.set_ylabel('Deflection at blade tip [$mm$]', fontsize = 18)
  #   ax.tick_params(axis='both', labelsize=18)
  #   plt.xticks(np.arange(0,361, 90))
  #   plt.title(r'$\lambda = 5$', fontsize = 22)
  #   plt.tight_layout()
  #   plt.grid(linestyle = '--', alpha = 0.25)
  #   ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
  #   fig.savefig("figures/deformation_TSR_5.png", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'png', transparent = False)
    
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
    
    # N = 600
    # # sample spacing
    # T = 1.0 / 800.0
    # x = np.linspace(0.0, N*T, N, endpoint=False)
    # y = np.sin(50.0 * 2.0*np.pi*x) + 2*np.sin(100 * 2.0*np.pi*(x + 180))
    # yf = np.fft.fft(y)
    # xf = np.fft.fftfreq(N, T)[:N//2]    
    # plt.plot(xf, 2.0/N * np.abs(yf[0:N//2]))
    # plt.grid()
    # fig = plt.subplots()
    # plt.plot(x, y)
    # plt.grid()
    
    # Commented-out FFT blocks: one-sided amplitude spectrum 2/N |FFT| of 10 000 samples (dt = 1 ms, i.e. 10 s
    # of steady operation, indices 24988:34988), frequency axis 0-20 Hz.
    #signal = flex6['d_ac_154'][24988:34988]
    # signal2 = aero['aero_loads_normal'][24988:34988]
    # N = len(signal2)
    # #fft = np.fft.fft(signal)
    # fft_aero = np.fft.fft(signal2)
    # xf = np.fft.fftfreq(N, 0.001)[:N//2]
    # #fft_mag = np.abs(fft)/len(fft)
    # fig, ax = plt.subplots()
    # #ax.plot(xf, 2.0/N*np.abs(fft[0:N//2]), label = 'RPM = 154 (TSR = 3)', linewidth = 2)
    # ax.plot(xf, 2.0/N*np.abs(fft_aero[0:N//2]), '--', label = 'Aero_loads_TSR3', linewidth = 2)
    # ax.set_xlim([0, 20])
    # ax.set_ylim([0, 1])
    # plt.xticks(np.arange(0,20, 2))
    # ax.legend(loc='upper right', ncol=2, fontsize=12)
    
    # signal = aero['aero_loads_normal'][24988:34988]
    # N = len(signal)
    # fft = np.fft.fft(signal)
    # xf = np.fft.fftfreq(N, 0.001)[:N//2]
    # #fft_mag = np.abs(fft)/len(fft)
    # fig, ax = plt.subplots()
    # ax.plot(xf, 2.0/N*np.abs(fft[0:N//2]), label = 'aero_loads_normal', linewidth = 2)
    # ax.set_xlim([0, 20])
    # ax.set_ylim([0, 1])
    # plt.xticks(np.arange(0,20, 2))
    # ax.legend(loc='upper right', ncol=2, fontsize=12)
    
    # signal = aero['aero_loads_tangential'][24988:34988]
    # N = len(signal)
    # fft = np.fft.fft(signal)
    # xf = np.fft.fftfreq(N, 0.001)[:N//2]
    # #fft_mag = np.abs(fft)/len(fft)
    # fig, ax = plt.subplots()
    # ax.plot(xf, 2.0/N*np.abs(fft[0:N//2]), label = 'aero_loads_tangential', linewidth = 2)
    # ax.set_xlim([0, 20])
    # ax.set_ylim([0, 1])
    # plt.xticks(np.arange(0,20, 2))
    # ax.legend(loc='upper right', ncol=2, fontsize=12)
    
    # fig, ax = plt.subplots()
    # ax.plot(flex3['time0'], flex3['d_ac_154'], red, label = 'Blade 1', linewidth = 2)
    # ax.plot(flex3['time0'], flex3['d_ac_b2_154'], cyan, label = 'Blade 2', linewidth = 2)
    # ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    # ax.set_xlim([0, 360])
    # ax.set_ylim([27, 35])
    # ax.set_ylabel('Deflection at blade tip stiff CB[$mm$]', fontsize = 18)
    # ax.tick_params(axis='both', labelsize=18)
    # #plt.xticks(np.arange(0,361, 90))
    # plt.title(r'$\lambda = 3$', fontsize = 22)
    # plt.tight_layout()
    # plt.grid(linestyle = '--', alpha = 0.25)
    # ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
    # fig.savefig("figures/deformation_TSR_3_stiff_CB.png", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'png', transparent = False)
  
    # fig, ax = plt.subplots()
    # ax.plot(flex4['time0'], flex4['d_ac_154'], red, label = 'Blade 1', linewidth = 2)
    # ax.plot(flex4['time0'], flex4['d_ac_b2_154'], cyan, label = 'Blade 2', linewidth = 2)
    # ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    # ax.set_xlim([0, 360])
    # ax.set_ylim([27, 35])
    # ax.set_ylabel('Deflection at blade tip stiff tower_CB[$mm$]', fontsize = 18)
    # ax.tick_params(axis='both', labelsize=18)
    # #plt.xticks(np.arange(0,361, 90))
    # plt.title(r'$\lambda = 3$', fontsize = 22)
    # plt.tight_layout()
    # plt.grid(linestyle = '--', alpha = 0.25)
    # ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
    # fig.savefig("figures/deformation_TSR_3_stiff_CB_tower.png", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'png', transparent = False)
    
    # fig, ax = plt.subplots()
    # ax.plot(flex5['time0'], flex5['d_ac_154'], red, label = 'Blade 1', linewidth = 2)
    # #ax.plot(flex5['time0'], flex5['d_ac_b2_154'], cyan, label = 'Blade 2', linewidth = 2)
    # ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 18)
    # ax.set_xlim([0, 360])
    # ax.set_ylim([27, 35])
    # ax.set_ylabel('Deflection at blade tip stiff CB ublb[$mm$]', fontsize = 18)
    # ax.tick_params(axis='both', labelsize=18)
    # #plt.xticks(np.arange(0,361, 90))
    # plt.title(r'$\lambda = 3$', fontsize = 22)
    # plt.tight_layout()
    # plt.grid(linestyle = '--', alpha = 0.25)
    # ax.legend(loc = 'upper right', ncol = 2, fontsize=12)
    # fig.savefig("figures/deformation_TSR_3_stiff_CB_ublb.png", dpi=1200, bbox_inches = 'tight', pad_inches = 0, format = 'png', transparent = False)
    
    # signal = flex1['d_ac_205'][24988:34988]
    # N = len(signal)
    # fft = np.fft.fft(signal)
    # xf = np.fft.fftfreq(N, 0.001)[:N//2]
    # #fft_mag = np.abs(fft)/len(fft)
    # fig, ax = plt.subplots()
    # ax.plot(xf, 2.0/N*np.abs(fft[0:N//2]), label = 'RPM = 205 (TSR = 4)', linewidth = 2)
    # ax.set_xlim([0, 20])
    # ax.set_ylim([0, 1.5])
    # plt.xticks(np.arange(0,20, 2))
    # ax.legend(loc='upper right', ncol=2, fontsize=12)
    
    # signal = flex2['d_ac_256'][24988:34988]
    # N = len(signal)
    # fft = np.fft.fft(signal)
    # xf = np.fft.fftfreq(N, 0.001)[:N//2]
    # #fft_mag = np.abs(fft)/len(fft)
    # fig, ax = plt.subplots()
    # ax.plot(xf, 2.0/N*np.abs(fft[0:N//2]), label = 'RPM = 256 (TSR = 5)', linewidth = 2)
    # ax.set_xlim([0, 20])
    # ax.set_ylim([0, 3])
    # plt.xticks(np.arange(0,20, 2))
    # ax.legend(loc='upper right', ncol=2, fontsize=12)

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
