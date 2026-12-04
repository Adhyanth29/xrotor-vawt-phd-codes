% plot_polars_comparison.m - quick check comparing two airfoil lift polars C_l(alpha) used as turbinesFoam inputs:
% NACA0021 at Re = 1.5e7 (file kept in the full-scale X-Rotor case folder Xrotor_P0/system; in Phys. Fluids 2024 this
% is the H-Rotor polar, the X-Rotor blades use NACA0025 -> NACA0008) and NACA0025 at Re = 5e6 (Ming Huang H-Rotor
% case 'Ming_rotor/L005_NDS'). Not linked to a publication (quick check).
% The Reynolds numbers are those in the polar file names (presumably the chord Reynolds number of the polar data).
% Inputs : the turbinesFoam polar files (OpenFOAM list format, read by read_polar_turbinesfoam.m) at the
%          hard-coded absolute paths below (drive O:). Output: figure 1 only, nothing saved.
% Depends on: read_polar_turbinesfoam.m.
clear all

path_15m = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/Xrotor_P0/system/NACA0021_Re1p5e7');  % NOTE: hard-coded absolute path; polar file of NACA0021, Re = 1.5e7
path_5m = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/Ming_rotor/L005_NDS/system/NACA0025_5e6');  % NOTE: hard-coded absolute path; polar file of NACA0025, Re = 5e6

[alpha_list_5m, cl_list_5m, cd_list_5m] = read_polar_turbinesfoam(path_5m);  %Reads the input list of polars from 5million Re for NACA0025
[alpha_list_15m, cl_list_15m, cd_list_15m] = read_polar_turbinesfoam(path_15m);  %Reads the input list of polars from 15million Re for NACA0025


figure(1)
plot(alpha_list_15m, cl_list_15m, 'DisplayName', 'NACA0021 15m')  % alpha in deg (as tabulated in the turbinesFoam input), C_l [-]
hold on
plot(alpha_list_5m, cl_list_5m, 'DisplayName', 'NACA0025 5m')
legend()
xlabel('$\alpha$', 'Interpreter', 'latex')
ylabel('$C_l$', 'Interpreter', 'latex')