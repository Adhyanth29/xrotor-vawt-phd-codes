# plot_ac_files.py - collection of plotting snippets for 2D actuator-cylinder (2DAC) results of the full-scale and
# the scaled (lab-scale, D = 1.5 m) X-Rotor (XROTOR project / Simcenter coupling work).
#
# NOTE: every plotting block is commented out; as it stands the script only defines colours and calls plt.show().
# Uncomment one block at a time to reproduce a figure. Inputs used by the blocks:
#   - cp_ct_height.csv / cp_ct_height_full_Xrotor.csv written by vawt_engine.model() (slice C_p, C_t vs height),
#   - simulations\case_XRotor_Uinf_4_tsr_40_pitch_0.0.xls and case_FullXRotor_Uinf_4_tsr_40_pitch_0.xls
#     (workbooks of x_rotor_main.calculate_solution_performance, sheet NormalForce_N_per_m),
#   - X-Rotor.xlsx, X-Rotor-tapered.xlsx, X-Rotor-highRE.xlsx, 'Default Dataset.csv' (C_P / C_T vs TSR tables).
# Several of these are read from hard-coded absolute Windows/OneDrive folders. Outputs: PNGs in figures/.
# Not linked to a specific journal figure; the plots compare full-scale and scaled X-Rotor AC results.
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
# NOTE: unused import (sympy.true); kept.
from sympy import true
import pandas as pd
import numpy as np

# TU Delft house-style colours.
cyan = '#00A6D6'
dark_blue = '#0066a2'
light_blue = '#82d7c6'
green = '#00a390'
light_green = '#99d28c'
red = '#c3312f'
orange = '#eb7245'
yellow = '#f1be3e'
black = '#000000'


# Block 1: slice power and thrust coefficients C_p, C_t (twin y-axes) versus height [m] -> figures/Cp_CtvsHeight.png.
# The plot title says full-scale X-Rotor; the plotted columns come from cp_ct_height.csv (variable a), while
# cp_ct_height_full_Xrotor.csv (variable b) is read but not plotted in this block.
# folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\XROTOR Design\\XRotor_beam_elements\\Scaled_model_test\\motion\\'
# #folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\Actuator Cylinder Codes\\Carlos AC Code\\Calculations\\'
# a = pd.read_csv(folder + 'cp_ct_height.csv')
# b = pd.read_csv(folder + 'cp_ct_height_full_Xrotor.csv')
# # df = pd.read_excel('simulations\\case_XRotor_Uinf_4_tsr_40_pitch_0.0.xls', sheet_name = 'NormalForce_N_per_m', index_col = 0)
# # df2 = pd.read_excel('simulations\\case_FullXRotor_Uinf_4_tsr_40_pitch_0.xls', sheet_name = 'NormalForce_N_per_m', index_col = 0)
# cp_local = a['Cp']
# height = a['height']
# ct_local = a['Ct']
# fig, ax = plt.subplots()
# l1, = ax.plot(height, cp_local, cyan, label='Cp', linewidth = 2)
# ax.set_ylabel(r'$C_p$', fontsize = 18)
# ax.set_ylim([0.1, 0.9])
# ax1 = ax.twinx()
# l2, = ax1.plot(height, ct_local, red, linestyle= 'dashed', label = 'Ct', linewidth = 2)
# ax1.set_ylabel(r'$C_t$', fontsize = 18)
# ax1.set_ylim([0.1, 0.9])
# ax.set_xlabel('Height h [m]', fontsize = 18)
# plt.legend([l1, l2], [r'$C_p$', r'$C_t$'], fontsize = 12, loc='best', ncol=2)
# plt.title('Cp & Ct distribution for Full-scale X-Rotor', fontsize = 16)
# ax.tick_params(axis='both', labelsize = 16)
# ax1.tick_params(axis = 'y', labelsize = 16)
# plt.grid(linestyle = '--', alpha = 0.25)
# plt.tight_layout()
# #fig.savefig("figures/Cp_CtvsHeight.eps",dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'eps', transparent = True)
# fig.savefig("figures/Cp_CtvsHeight.png",dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'png', transparent = 'True')

# Block 2: normal load coefficient C_n = F_n / (0.5 rho (16 m/s)^2 c) versus azimuth for one slice (row -33 of the
# NormalForce_N_per_m sheet), scaled (c = 0.075 m) vs full-scale (c = 7.5 m) X-Rotor. The reference speed 16 m/s is
# hard-coded; it equals lambda*U_inf = 4*4 m/s (tip speed) for the case named in the file (Uinf_4, tsr_40).
# Azimuth grid 1.25:2.5:360 deg (144 elements) -> figures/Upper_tip_FullvsScaled.png.
#df = pd.read_csv(folder + 'ac_0_pitch_250_rpm_ramp_10sec_33p5total.csv')
#df = pd.read_excel('simulations\\case_XRotor_Uinf_4_tsr_40_pitch_0.0.xls', sheet_name = 'NormalForce_N_per_m', index_col = 0)
# df2 = pd.read_excel('simulations\\case_FullXRotor_Uinf_4_tsr_40_pitch_0.xls', sheet_name = 'NormalForce_N_per_m', index_col = 0)
# fig, ax = plt.subplots()
# theta = np.arange(1.25, 360, 2.5)
# theta2 = np.roll(theta, int(len(theta)/2))
# ax.plot(theta, df.iloc[[-33],:].transpose()/(0.5*1.225*16*16*0.075), color = cyan, markersize = 3, linewidth = 2)
# ax.plot(theta, df2.iloc[[-33],:].transpose()/(0.5*1.225*16*16*7.5), color = red, markersize = 3, linewidth = 2)
# #ax.plot(df['theta (deg)'], df['ub1_fn_2 (N)'], '.', color = cyan, label='Blade 2', markersize = 0.5)
# #ax.plot(df.head(1), df.tail(1), '.', color = cyan, markersize = 0.5)
# labels = ['Full-scale X-Rotor', 'Scaled X-Rotor']
# c = [red, cyan]
# line = [Line2D([0], [0], label=labels, color = col) for col in c]
# #handles.extend([line])
# plt.legend(line, labels, fontsize = 12, loc = 'upper right')
# ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 16)
# ax.set_ylabel(r'Normal load coefficient, $C_n$ [-]', fontsize = 16)
# ax.tick_params(axis='both', labelsize=16)
# plt.tight_layout()
# #plt.box(False)
# ax.set_ylim([-1, 1])
# plt.xlim([0, 360])
# plt.grid(linestyle = '--', alpha = 0.25)
# plt.xticks(np.arange(0,361, 90))
#ax.legend(loc='upper center', ncol=2, fontsize=12)
#fig.savefig("figures/Upper_tip_FullvsScaled.png", dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'png', transparent = True)

# Block 3: normal load per unit span [N/m] of the last slice (row -1) versus azimuth for blade 1, and the same
# curve shifted by 180 deg (np.roll by half the elements) for blade 2 -> figures/UppervsTheta.png.
# fig, ax = plt.subplots()
# theta = np.arange(1.25, 360, 2.5)
# theta2 = np.roll(theta, int(len(theta)/2))
# ax.plot(theta, df.iloc[[-1],:].transpose(), color = red, markersize = 3, linewidth = 2)
# ax.plot(theta2, df.iloc[[-1],:].transpose(), '.', color = cyan, markersize = 3, linewidth = 2)
# #ax.plot(df['theta (deg)'], df['ub1_fn_2 (N)'], '.', color = cyan, label='Blade 2', markersize = 0.5)
# #ax.plot(df.head(1), df.tail(1), '.', color = cyan, markersize = 0.5)
# labels = ['Blade 1', 'Blade 2']
# c = [red, cyan]
# line = [Line2D([0], [0], label=labels, color = col) for col in c]
# #handles.extend([line])
# plt.legend(line, labels, fontsize = 12, loc = 'upper right', ncol = 2)
# ax.set_xlabel(r'Azimuth $\theta$ [deg]', fontsize = 16)
# ax.set_ylabel('Normal load [N/m]', fontsize = 16)
# ax.tick_params(axis='both', labelsize=16)
# plt.tight_layout()
# ax.set_ylim([-10, 10])
# plt.xlim([0, 360])
# plt.grid(linestyle = '--', alpha = 0.25)
# plt.xticks(np.arange(0,361, 90))
# #ax.legend(loc='upper center', ncol=2, fontsize=12)
# fig.savefig("figures/UppervsTheta.png", dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'png', transparent = True)

# Block 4: rotor thrust coefficient C_T versus tip-speed ratio from the X-Rotor.xlsx (cyan) and
# X-Rotor-tapered.xlsx (red) tables -> figures/CTvsTSR.png.
# folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\Actuator Cylinder Codes\\Actuator Cylinder - XROTOR - Adhyanth\\figures\\'
# file1 = 'X-Rotor.xlsx'
# file2 = 'Default Dataset.csv'
# file3 = 'X-Rotor-highRE.xlsx'
# file4 = 'X-Rotor-tapered.xlsx'
# val = pd.read_excel(folder + file1)
# bruce = pd.read_csv(folder + file2)
# big = pd.read_excel(folder + file3)
# tapered = pd.read_excel(folder + file4)
# fig, ax = plt.subplots()
# ax.plot(val.TSR, val.Ct, color = cyan, markersize = 0.5)
# #ax.plot(big.TSR, big.Cp, '--', color = black, markersize = 0.5)
# ax.plot(tapered.TSR, tapered.Ct, color = red, markersize = 0.5)
# #ax.plot(bruce['TSR'], bruce['CP'], color = red, markersize = 0.5)
# c = [red, cyan]
# labels = ['Full scale X-Rotor', 'Scaled X-Rotor']
# line = [Line2D([0], [0], label=labels, color = col) for col in c]
# #handles.extend([line])
# plt.legend(line, labels, fontsize = 10, loc = 'best')
# ax.set_xlabel(r'Tip-speed ratio $\lambda$', fontsize = 18)
# ax.set_ylabel(r'$C_t$', fontsize = 18)
# ax.tick_params(axis='both', labelsize=16)
# plt.tight_layout()
# ax.set_ylim([0, 1])
# plt.xlim([0, 7])
# plt.grid(linestyle = '--', alpha = 0.5)
# plt.xticks(np.arange(0, 6.1, 1))
# #ax.legend(loc='upper center', ncol=2, fontsize=12)
# fig.savefig("figures/CTvsTSR.png", dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'png', transparent = True)


# Block 5: slice C_p versus non-dimensional height (height / 1.284) for the scaled (cyan) and full-scale (red)
# X-Rotor -> figures/CpvsHeight.png. The normalising length 1.284 is hard-coded (meaning not stated in the code).
# folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\XROTOR Design\\XRotor_beam_elements\\Scaled_model_test\\motion\\'
# a = pd.read_csv(folder + 'cp_ct_height.csv')
# b = pd.read_csv(folder + 'cp_ct_height_full_Xrotor.csv')
# cp_local = a['Cp']
# height = a['height']
# ct_local = a['Ct']
# fig, ax = plt.subplots()
# ax.plot(height/1.284, cp_local, color = cyan, markersize = 0.5)
# #ax.plot(big.TSR, big.Cp, '--', color = black, markersize = 0.5)
# ax.plot(height/1.284, b['Cp'], color = red, markersize = 0.5)
# #ax.plot(bruce['TSR'], bruce['CP'], color = red, markersize = 0.5)
# c = [red, cyan]
# labels = ['Full scale X-Rotor', 'Scaled X-Rotor']
# line = [Line2D([0], [0], label=labels, color = col) for col in c]
# #handles.extend([line])
# plt.legend(line, labels, fontsize = 10, loc = 'best')
# ax.set_xlabel(r'Non-dimensional height [-]', fontsize = 18)
# ax.set_ylabel(r'$C_p$', fontsize = 18)
# ax.tick_params(axis='both', labelsize=16)
# plt.tight_layout()
# ax.set_ylim([0.1, 0.6])
# plt.xlim([-0.5, 0.75])
# plt.grid(linestyle = '--', alpha = 0.5)
# plt.xticks(np.arange(-0.5, 0.76, 0.25))
# #ax.legend(loc='upper center', ncol=2, fontsize=12)
# fig.savefig("figures/CpvsHeight.png",dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'png', transparent = 'True')

plt.show()