% plot_ALM_CACTUS_rotor_performance.m - sensitivity of the ALM (turbinesFoam) blade loads to the Gaussian
% projection width ratio eps/Delta_grid and the rotor-zone mesh size Delta_grid (D/20, D/34, D/40), benchmarked
% against the CACTUS free-wake vortex model, for the full-scale H-Rotor (D = 122.55 m) and X-Rotor (D = 150 m)
% at lambda = 4, U_inf = 12 m/s, zero pitch.
% Matches Phys. Fluids 36, 127161 (2024), Appendix A (evidence: exported into a Publications/Journals figure folder;
% cases, colours, CACTUS reference and normalisation agree with the captions): Fig. 13 (sensitivity_hrotor.eps,
% H-Rotor) and
% Fig. 14 (sensitivity_xrotor.eps, X-Rotor): azimuthal variation of the span-integrated normal force F_N (top)
% and tangential force F_T (bottom) of one blade (X-Rotor: upper + lower blade), normalised by 0.5 rho U^2 A.
% Green = D/20, red = D/40, increasing opacity = increasing eps/Delta_grid, dashed = CACTUS.
% Inputs : turbinesFoam postProcessing/actuatorLineElements/0/ csv files of the case folders below and the
%          polar files in each case's system/ folder (hard-coded absolute paths on drive O:); CACTUS
%          ElementData/RevData csv + .geom for the H-Rotor (hard-coded absolute OneDrive path); cactus.mat
%          (struct array 'cactus' with the X-Rotor CACTUS loads); colour.mat.
% Outputs: <path_name>/sensitivity_hrotor.eps and sensitivity_xrotor.eps.
% Depends on: calculate_hrotor_performance_parameters.m, calculate_xrotor_performance_parameters.m (these
% recompute the element lift/drag from the sampled alpha and the input polars, apply the turbinesFoam end-effect
% factor, project to F_n/F_t and keep the second-to-last simulated revolution), ReadCACTUSFile.m,
% read_polar_turbinesfoam.m, interpolate_Cl_Cd.m.
% NOTE: calculate_hrotor_performance_parameters.m calls 'close all' and 'load colour' internally.
% NOTE: the ALM curves are therefore post-processed loads (static polar look-up at the sampled alpha), not the
% forces turbinesFoam applied. In both helpers the F_n/F_t projection uses cosd(alpha - pitch) with alpha of the
% LAST element read (column vector, implicit expansion) for all elements; this matters most for the coned,
% tapered X-Rotor (Fig. 14), where alpha varies along the span. See the helper files.
% The paper text (Appendix A) reads the figures as: eps/Delta_grid = 2.5 at D/20 chosen for the H-Rotor, doubled
% to 5 at D/40 to keep the physical eps; eps/Delta_grid = 2 at D/40 for the X-Rotor.
%% Script to plot the CACTUS and ALM rotor loads
clear all

load colour


%% Path to store images for the journal
% Output folder for the exported figures (relative to Adhyanth_cases); presumably the working folder of the Phys.
% Fluids 2024 paper (the study in which the lower blades are pitched as well).
path_name = '../../Publications/Journals/Wake recovery of X-Rotor with lower blade pitch/figures/';

%% Rotor constants - ALM H-Rotor
% Full-scale H-Rotor scaled to the X-Rotor frontal area (Phys. Fluids 2024, Table I).
polar_name = 'NACA0021_Re1p5e7';  % Adhyanth H-Rotor
pitch = 0;  % fixed blade pitch offset [deg]

blade_span = 105;  % blade span = rotor height H [m]
rho = 1.225;  % air density [kg/m^3]
chord = 4.61;  % blade chord [m]
U = 12;  % freestream velocity [m/s]
tsr = 4;  % tip-speed ratio lambda [-]
D = 122.55;  % H-Rotor diameter [m]
A = blade_span*D;  % frontal area H*D [m^2] (~12870 m^2, equal to the X-Rotor)
n = 2;  % number of blades
n_el = 30;  % number of actuator-line elements per blade
flip_flag = 0;  % 1 would reverse the load time series (if blade 1 started at 270 deg); 0 = no flip

%% Read ALM file and calculate Ct, Cp, Ft, and Fn for H-Rotor

% Each block reads one ALM case and returns, over one revolution (azimuth [deg], 0-360):
% cp, ct (streamwise), ct_lat (lateral) rotor coefficients [-] and fn, ft = span-integrated normal and
% tangential force on blade 1 [N]. Struct names: alm_ep<eps/Delta_grid>_d<D/Delta_grid>.
%Epsilon 1 - D/20
path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_mesh_control_attempt7_eps1/postProcessing/actuatorLineElements/0/', pitch);  % Adhyanth H-Rotor
[alm_ep1_d20.cp, alm_ep1_d20.ct, alm_ep1_d20.ct_lat, alm_ep1_d20.fn, alm_ep1_d20.ft, alm_ep1_d20.azimuth] = calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch);

%Epsilon 2 - D/20
path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_mesh_control_attempt7_eps2/postProcessing/actuatorLineElements/0/', pitch);  % Adhyanth H-Rotor
[alm_ep2_d20.cp, alm_ep2_d20.ct, alm_ealm_ep2_d20p5_d40.ct_lat, alm_ep2_d20.fn, alm_ep2_d20.ft, alm_ep2_d20.azimuth] = calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch);  % NOTE: 3rd output goes to a misspelt struct name, so alm_ep2_d20.ct_lat is not set (unused anyway)

%Epsilon 2.5 - D/20
path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_mesh_control_attempt7_eps2p5/postProcessing/actuatorLineElements/0/', pitch);  % Adhyanth H-Rotor
[alm_ep2p5_d20.cp, alm_ep2p5_d20.ct, alm_ep2p5_d20.ct_lat, alm_ep2p5_d20.fn, alm_ep2p5_d20.ft, alm_ep2p5_d20.azimuth] = calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch);

%Epsilon 3 - D/20
path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_mesh_control_attempt7_eps3/postProcessing/actuatorLineElements/0/', pitch);  % Adhyanth H-Rotor
[alm_ep3_d20.cp, alm_ep3_d20.ct, alm_ep3_d20.ct_lat, alm_ep3_d20.fn, alm_ep3_d20.ft, alm_ep3_d20.azimuth] = calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch);

%Epsilon 4 - D/20
path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_mesh_control_attempt7_eps4/postProcessing/actuatorLineElements/0/', pitch);  % Adhyanth H-Rotor
[alm_ep4_d20.cp, alm_ep4_d20.ct, alm_ep4_d20.ct_lat, alm_ep4_d20.fn, alm_ep4_d20.ft, alm_ep4_d20.azimuth] = calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch);

%Epsilon 2 - D/40
path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_new_epsilon2_refined/postProcessing/actuatorLineElements/0/', pitch);  % Adhyanth H-Rotor
[alm_ep2_d40.cp, alm_ep2_d40.ct, alm_ep2_d40.ct_lat, alm_ep2_d40.fn, alm_ep2_d40.ft, alm_ep2_d40.azimuth] = calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch);

%Epsilon 5 - D/40
path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_new_epsilon5_refined/postProcessing/actuatorLineElements/0/', pitch);  % Adhyanth H-Rotor
[alm_ep5_d40.cp, alm_ep5_d40.ct, alm_ep5_d40.ct_lat, alm_ep5_d40.fn, alm_ep5_d40.ft, alm_ep5_d40.azimuth] = calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch);

%% Read CACTUS file and calculate Ct, Cp, Ft, and Fn
% CACTUS benchmark for the same H-Rotor (72 azimuthal steps per revolution, 36 blade elements).
path_cactus = 'C:\Users\adhyanthgiriaj\OneDrive - Delft University of Technology\PhD Content\CACTUS Codes\CACTUS_master\bin\output\';
filenameCACTUS = append(path_cactus, 'hvawt_U12_TSR40_chord_4.6_ElementData.csv');
filenamePowerCACTUS = append(path_cactus, 'hvawt_U12_TSR40_chord_4.6_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus, 'HVAWT_chord4.6.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho,36,D/2,U,pitch, 72);  %The 72 here is case specific as this benchmark was done for 72 azimuthal resolutions for CACTUS

% Derived CACTUS quantities. Arrays are [element x azimuth]; NormalForce/TangentialForce are per unit
% span [N/m] (from ReadCACTUSFile), El_Len is the element span [m], so sum(El_Len.*F) over elements gives
% the span-integrated blade force [N]. VA is a blade inclination angle, zero for the H-Rotor (cos(VA) = 1).
cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;  % inclination angle (all zeros here); used in radians in cos(VA) below
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;  % torque contribution per unit span [N m/m]
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);  % streamwise force per unit span: -F_t cos(theta) + F_n cos(VA) sin(theta) [N/m]
cactus.NormalMom = cactus.NormalForce .* cactus.Span;  % normal-force moment arm by span coordinate (not used below)

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);  % span-integrated quantities [N m], [N] per azimuth
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);




%% Plotting Force normal and tangential
% Corresponds to Fig. 13 of Phys. Fluids 2024 (see header): H-Rotor F_N (top tile) and F_T (bottom tile) vs azimuth
% theta [deg],
% normalised by F_non_dim = 0.5 rho U^2 A [N].
F_non_dim = (0.5*rho*U^2*A);  % normalisation force 0.5 rho U^2 A [N]
Normal_TangForce = figure('position', [0,50, 600, 500],'Renderer','painters');
tcl = tiledlayout(2,1,'TileSpacing', 'tight');

ax1 = nexttile(tcl);
plot(alm_ep1_d20.azimuth, alm_ep1_d20.fn/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 1'), color=[51/256, 160/256, 44/256, 0.3])
hold on
plot(alm_ep2_d20.azimuth, alm_ep2_d20.fn/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 2'), color=[51/256, 160/256, 44/256, 0.4])
plot(alm_ep2p5_d20.azimuth, alm_ep2p5_d20.fn/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 2.5'),color=[51/256, 160/256, 44/256, 0.6])
plot(alm_ep3_d20.azimuth, alm_ep3_d20.fn/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 3'), color=[51/256, 160/256, 44/256, 0.8])
plot(alm_ep4_d20.azimuth, alm_ep4_d20.fn/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 4'), color=[51/256, 160/256, 44/256, 1])
plot(alm_ep2_d40.azimuth, alm_ep2_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2'), color=[195/256, 49/256, 47/256, 0.5])
plot(alm_ep5_d40.azimuth, alm_ep5_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 5'), color=[195/256, 49/256, 47/256, 1])
plot(cactus.Azimuth(1,:), cactus.NormalForce_integrated/F_non_dim, '--', 'DisplayName', 'CACTUS')
leg = legend(location='northoutside', NumColumns= 4);
leg.AutoUpdate = 'off';
ylabel('Normal Force $F_N$', Interpreter='latex')
yticks([-0.8:0.4:0.8])
xticks([0:90:360])
xticklabels([""])
xlim([0, 360])

ax2 = nexttile(tcl);
plot(alm_ep1_d20.azimuth, alm_ep1_d20.ft/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 1'), color=[51/256, 160/256, 44/256, 0.3])
hold on
plot(alm_ep2_d20.azimuth, alm_ep2_d20.ft/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 2'), color=[51/256, 160/256, 44/256, 0.4])
plot(alm_ep2p5_d20.azimuth, alm_ep2p5_d20.ft/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 2.5'),color=[51/256, 160/256, 44/256, 0.6])
plot(alm_ep3_d20.azimuth, alm_ep3_d20.ft/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 3'), color=[51/256, 160/256, 44/256, 0.8])
plot(alm_ep4_d20.azimuth, alm_ep4_d20.ft/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 4'), color=[51/256, 160/256, 44/256, 1])
plot(alm_ep2_d40.azimuth, alm_ep2_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2'), color=[195/256, 49/256, 47/256, 0.5])
plot(alm_ep5_d40.azimuth, alm_ep5_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 5'), color=[195/256, 49/256, 47/256, 1])
plot(cactus.Azimuth(1,:), cactus.TangentialForce_integrated/F_non_dim,  '--', 'DisplayName', 'CACTUS', color=colour.pastel_dark_blue)

ylabel('Tangential Force $F_T$', Interpreter='latex')
xlabel('Azimuth \theta [deg]')
yticks([-0:0.04:0.16])
xticks([0:90:360])
xlim([0, 360])
set(ax1,'TickLabelInterpreter', 'latex')
set(ax2,'TickLabelInterpreter', 'latex')

exportgraphics(Normal_TangForce, append(path_name,'sensitivity_hrotor.eps'));
%% Plotting thrust
% ThrustForce = figure(3);
% plot(alm_ep1_d20.azimuth, alm_ep1_d20.ct, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 1, C_t = %g',mean(alm_ep1_d20.ct)))
% hold on
% plot(alm_ep2_d20.azimuth, alm_ep2_d20.ct, 'DisplayName', sprintf(' D/20 \\epsilon/\\delta_x = 2, C_t = %g',mean(alm_ep2_d20.ct)))
% plot(alm_ep2p5_d20.azimuth, alm_ep2p5_d20.ct, 'DisplayName', sprintf(' D/20 \\epsilon/\\delta_x = 2.5, C_t = %g',mean(alm_ep2p5_d20.ct)))
% plot(alm_ep3_d20.azimuth, alm_ep3_d20.ct, 'DisplayName', sprintf(' D/20\\epsilon/\\delta_x = 3, C_t = %g',mean(alm_ep3_d20.ct)))
% plot(alm_ep4_d20.azimuth, alm_ep4_d20.ct, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 4, C_t = %g',mean(alm_ep4_d20.ct)))
% plot(alm_ep2_d40.azimuth, alm_ep2_d40.ct, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2, C_t = %g',mean(alm_ep2_d40.ct)'))
% plot(alm_ep5_d40.azimuth, alm_ep5_d40.ct, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 5, C_t = %g',mean(alm_ep5_d40.ct)'))
% plot(cactus.Azimuth(1,:), 2*cactus.Thrust_integrated/F_non_dim,  '--', 'DisplayName', sprintf('CACTUS, C_t = %g',mean(2*cactus.Thrust_integrated/F_non_dim))) %2 is there for 2 bladed
% legend('location','eastoutside')
% ylabel('Thrust')
% xlabel('Azimuth')
% xticks([0:90:360])
% xlim([0, 360])



%% Rotor constants ALM X-Rotor
% Full-scale X-Rotor geometry (WES 2024 Table 2). polar_name lists the 18 turbinesFoam polar files from
% NACA0008 to NACA0025 at Re = 1.5e7; the helper uses them in this order for the lower blade (elements ordered
% tip -> root) and in reverse order for the upper blade (elements ordered root -> tip).
polar_name = ['NACA0008_Re1p5e7'; 'NACA0009_Re1p5e7'; 'NACA0010_Re1p5e7'; ...
    'NACA0011_Re1p5e7'; 'NACA0012_Re1p5e7'; 'NACA0013_Re1p5e7'; ...
    'NACA0014_Re1p5e7'; 'NACA0015_Re1p5e7'; 'NACA0016_Re1p5e7'; ...
    'NACA0017_Re1p5e7'; 'NACA0018_Re1p5e7'; 'NACA0019_Re1p5e7'; ...
    'NACA0020_Re1p5e7'; 'NACA0021_Re1p5e7'; 'NACA0022_Re1p5e7'; ...
    'NACA0023_Re1p5e7'; 'NACA0024_Re1p5e7'; 'NACA0025_Re1p5e7'];

pitch = 0;  % fixed pitch offset [deg] (upper and lower blades)
turbine_count = 1;  % not used below
blade_span_upper = 100;  % upper blade length [m]
blade_span_lower = 65;  % lower blade length [m]
rho = 1.225;
chord_upper = [10 9.71 9.41 9.12 8.82 8.53 8.24 7.94 7.65 7.35 7.06 6.76 6.47 6.18 5.88 5.59 5.29 5];  % chord of the 18 upper-blade elements [m], root (10 m) -> tip (5 m)
chord_lower = [7 7.41 7.82 8.24 8.65 9.06 9.47 9.88 10.29 10.71 11.12 11.53 11.94 12.35 12.76 13.18 13.59 14];  % chord of the 18 lower-blade elements [m], tip (7 m) -> root (14 m)

height_lower = [42.1 39.62 37.15 34.67 32.19 29.72 27.24 24.76 22.29 19.81 17.34 14.86 12.38 9.91 7.43 4.95 2.48 0];  % vertical distance of the lower-blade elements below the root [m], tip -> root
height_upper = [0 5.09 10.19 15.28 20.38 25.47 30.56 35.66 40.75 45.85 50.94 56.04 61.13 66.22 71.32 76.41 81.51 86.6];  % height of the upper-blade elements above the root [m], root -> tip
n = 2;  % number of blade pairs (2 upper + 2 lower blades)
U = 12;
tsr = 4;
D_x = 150;  % X-Rotor tip diameter [m]
A = 12870;  % X-Rotor frontal area [m^2]
n_el_x = 18;  % actuator-line elements per blade
flip_flag = 0;


%% Read file to get Ct, Cp stuff for X-Rotor
% X-Rotor ALM cases at zero pitch for different meshes and eps/Delta_grid. Outputs as for the H-Rotor,
% with ct_x = streamwise and ct_y = lateral thrust coefficient and fn/ft summed over upper + lower blade [N].
% Struct names: x_eps<eps/Delta_grid>_d<D/Delta_grid>.

%X-Rotor D/34 Epsilon 2 pitch 0
% NOTE: the case below (mesh 'D/34' per the struct name) is computed but not plotted; the comments
% 'D/80' of the later blocks do not match the struct names '_d40' (Appendix A of the paper uses D/20 and D/40).
path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_P%g_lower_P%g/postProcessing/actuatorLineElements/0/', pitch, pitch);
[x_eps2_lower_d34.cp, x_eps2_lower_d34.ct_x, x_eps2_lower_d34.ct_y, x_eps2_lower_d34.fn, x_eps2_lower_d34.ft, x_eps2_lower_d34.azimuth] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

%X-Rotor D/20 Epsilon 2.5 pitch 0
path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon2p5/postProcessing/actuatorLineElements/0/', pitch, pitch);
[x_eps2p5_d20.cp, x_eps2p5_d20.ct_x, x_eps2p5_d20.ct_y, x_eps2p5_d20.fn, x_eps2p5_d20.ft, x_eps2p5_d20.azimuth] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

%X-Rotor D/40 Epsilon 1 pitch 0
path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon1_turb_refined/postProcessing/actuatorLineElements/0/', pitch, pitch);
[x_eps1_d40.cp, x_eps1_d40.ct_x, x_eps1_d40.ct_y, x_eps1_d40.fn, x_eps1_d40.ft, x_eps1_d40.azimuth] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

%X-Rotor D/80 Epsilon 2 pitch 0
path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon2_turb_refined/postProcessing/actuatorLineElements/0/', pitch, pitch);
[x_eps2_d40.cp, x_eps2_d40.ct_x, x_eps2_d40.ct_y, x_eps2_d40.fn, x_eps2_d40.ft, x_eps2_d40.azimuth] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

%X-Rotor D/80 Epsilon 3 pitch 0
path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon3_turb_refined/postProcessing/actuatorLineElements/0/', pitch, pitch);
[x_eps3_d40.cp, x_eps3_d40.ct_x, x_eps3_d40.ct_y, x_eps3_d40.fn, x_eps3_d40.ft, x_eps3_d40.azimuth] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

%X-Rotor D/80 Epsilon 4 pitch 0
path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon4_turb_refined/postProcessing/actuatorLineElements/0/', pitch, pitch);
[x_eps4_d40.cp, x_eps4_d40.ct_x, x_eps4_d40.ct_y, x_eps4_d40.fn, x_eps4_d40.ft, x_eps4_d40.azimuth] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

%X-Rotor D/80 Epsilon 5 pitch 0
path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon5_turb_refined/postProcessing/actuatorLineElements/0/', pitch, pitch);
[x_eps5_d40.cp, x_eps5_d40.ct_x, x_eps5_d40.ct_y, x_eps5_d40.fn, x_eps5_d40.ft, x_eps5_d40.azimuth] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

%% X-Rotor cactus
% X-Rotor CACTUS loads from cactus.mat (created by another script). cactus(i,j) indexes a set of CACTUS
% runs; (2,5) is the case used as the zero-pitch benchmark here (index meaning not defined in this script).
% Normal/tangential force of the upper and lower blades are summed for comparison with the ALM fn/ft.
load cactus.mat 

i = 2;  % row index into the cactus struct array
j = 5;  % column index into the cactus struct array

x_cactus.Normal_force = cactus(i,j).NormalForceUpper + cactus(i,j).NormalForceLower;
x_cactus.Tang_force = cactus(i,j).TangentialForceUpper + cactus(i,j).TangentialForceLower;
x_cactus.Azimuth = cactus(i,j).Azimuth(1,:);
%% Plotting Force normal and tangential - XRotor
% Corresponds to Fig. 14 of Phys. Fluids 2024 (see header): X-Rotor F_N (top) and F_T (bottom) vs azimuth, normalised
% by 0.5 rho U^2 A.
F_non_dim = (0.5*rho*U^2*A);  % normalisation force 0.5 rho U^2 A [N]
Normal_TangForce = figure('position', [0,50, 600, 500],'Renderer','painters');
tcl = tiledlayout(2,1,'TileSpacing', 'tight');

ax1 = nexttile(tcl);
% plot(x_eps2_lower.azimuth, x_eps2_lower.fn/F_non_dim, 'DisplayName', sprintf('Lower \\epsilon/\\delta_x = 2'))
hold on
plot(x_eps2p5_d20.azimuth, x_eps2p5_d20.fn/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 2.5'), linewidth=2, color=[51/256, 160/256, 44/256, 0.3])
plot(x_eps1_d40.azimuth, x_eps1_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 1'), color=[195/256, 49/256, 47/256, 0.2])
plot(x_eps2_d40.azimuth, x_eps2_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2'), color=[195/256, 49/256, 47/256, 0.4])
plot(x_eps3_d40.azimuth, x_eps3_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 3'), color=[195/256, 49/256, 47/256, 0.6])
plot(x_eps4_d40.azimuth, x_eps4_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 4'), color=[195/256, 49/256, 47/256, 0.8])
plot(x_eps5_d40.azimuth, x_eps5_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 5'), color=[195/256, 49/256, 47/256, 1])
plot(x_cactus.Azimuth, x_cactus.Normal_force/F_non_dim, '--','DisplayName', sprintf('CACTUS'), color=colour.pastel_dark_blue)
leg = legend(location='northoutside', NumColumns= 4);
leg.AutoUpdate = 'off';
ylabel('Normal Force $F_N$', Interpreter='latex')
% yticks([-0.8:0.4:0.8])
xticks([0:90:360])
xticklabels([""])
xlim([0, 360])

ax2 = nexttile(tcl);
% plot(x_eps2_lower.azimuth, x_eps2_lower.ft/F_non_dim, 'DisplayName', sprintf('Lower \\epsilon/\\delta_x = 2'))
hold on
plot(x_eps2p5_d20.azimuth, x_eps2p5_d20.ft/F_non_dim, 'DisplayName', sprintf('D/20 \\epsilon/\\delta_x = 2.5'), linewidth=2, color=[51/256, 160/256, 44/256, 0.3])
plot(x_eps1_d40.azimuth, x_eps1_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 1'), color=[195/256, 49/256, 47/256, 0.2])
plot(x_eps2_d40.azimuth, x_eps2_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2'), color=[195/256, 49/256, 47/256, 0.4])
plot(x_eps3_d40.azimuth, x_eps3_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 3'), color=[195/256, 49/256, 47/256, 0.6])
plot(x_eps4_d40.azimuth, x_eps4_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 4'), color=[195/256, 49/256, 47/256, 0.8])
plot(x_eps5_d40.azimuth, x_eps5_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 5'), color=[195/256, 49/256, 47/256, 1])
plot(x_cactus.Azimuth, x_cactus.Tang_force/F_non_dim, '--','DisplayName', sprintf('CACTUS'), color=colour.pastel_dark_blue)

ylabel('Tangential Force $F_T$', Interpreter='latex')
xlabel('Azimuth \theta [deg]')
ylim([0, 0.35])
yticks([-0:0.1:0.35])
xticks([0:90:360])
xlim([0, 360])
set(ax1,'TickLabelInterpreter', 'latex')
set(ax2,'TickLabelInterpreter', 'latex')

exportgraphics(Normal_TangForce, append(path_name,'sensitivity_xrotor.eps'));