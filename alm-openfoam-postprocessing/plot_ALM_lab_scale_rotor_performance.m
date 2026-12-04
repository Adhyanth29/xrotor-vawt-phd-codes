% plot_ALM_lab_scale_rotor_performance.m - ALM (turbinesFoam) blade loads and angle of attack of the lab-scale
% X-Rotor with 0.6 m tip diameter. Part of the PhD thesis (lab-scale ALM validation), author-confirmed. (path_name
% points to the Publications/Journals folder 'Validation of lab scale X-Rotor (0.6m) wake with CACTUS and ALM', but no
% active export uses it.)
% Three parts: (1) span-integrated normal and tangential force vs azimuth for several eps/Delta_grid and
% dynamic-stall (DS) settings, normalised by 0.5 rho U^2 A; (2) streamwise thrust coefficient C_Tx vs azimuth;
% (3) azimuth-span contour maps of the angle of attack alpha for two polar/DS set-ups (exported figure).
% Inputs : turbinesFoam postProcessing/actuatorLineElements/0/ csv files of the case folders under
%          X_rotor_small (hard-coded absolute paths, drives D: and O:), the polar files named in polar_name in
%          each case's system/ folder, colour.mat, brewermap.m.
% Outputs: figures_sensitivity\angle_of_attack_variation.png (600 dpi); the force figure export is commented out.
% Depends on: calculate_xrotor_performance_parameters.m (returns cp, ct_x, ct_y, fn, ft, azimuth, alpha over the
% second-to-last revolution), read_polar_turbinesfoam.m, interpolate_Cl_Cd.m, brewermap.m.
% NOTE: in the current state only the cases x_eps2_sheldahl_loads and x_eps2_d40_ds_mod are read; the force and
% thrust sections use x_eps1_d40, x_eps2_d40, x_eps2_d40_ds, x_eps2_d40_fc, x_eps3_d40 ... whose read calls are
% commented out (and x_eps2_d40_fc is never read), so those sections only run after re-enabling the reads.
% NOTE: the helper computes torque/C_P with the full-scale root radius of 25 m hard-coded, so cp from it is not
% meaningful for this 0.6 m rotor; fn, ft, thrust coefficients and alpha do not depend on that radius (but see the
% polar / dynamic-stall NOTE at polar_name below).
%% Script to plot the ALM loads for the scaled X-Rotor (0.6m diamter)
clear all

load colour


%% Path to store images for the journal
% Figure folder named after a lab-scale validation study (status unknown); not used by the active exports.
path_name = '../../Publications/Journals/Validation of lab scale X-Rotor (0.6m) wake with CACTUS and ALM/figures/';
%% Rotor constants ALM X-Rotor
% Polar file names (turbinesFoam format) for the 18 elements of each blade: the same NACA0021 XFOIL polar
% (file label Re8e4, n_crit = 8) for all elements, since the lab-scale blades have a constant chord.
% NOTE: 'Re8e4' is only the label of the polar file (author-confirmed), not the operating chord Reynolds number: with c = 0.03 m,
% lambda = 5.55 and U = 2.7 m/s set below, lambda*U*c/nu is about 3e4 at the tip (nu = 1.5e-5 m^2/s) and lower inboard.
% NOTE: the helper recomputes lift/drag from the file of THIS name in each case's system/ folder with a static
% look-up (no dynamic-stall model). Whether that file is the polar actually used by the 'Sheldahl' and
% 'modified_polar' cases cannot be told from this script. fn, ft, ct, cp of dynamic-stall cases are therefore not
% the forces applied in the simulation (dynamic stall enters only through the sampled alpha and relative
% velocity); alpha is read directly from the turbinesFoam element files and is not affected.
polar_name = ['NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; ...
    'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; ...
    'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; ...
    'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; ...
    'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; ...
    'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'; 'NACA0021_Re8e4_xfoil_ncrit8'];

% polar_name = ['NACA0012_2e4exp'; 'NACA0012_2e4exp'; 'NACA0012_2e4exp'; ...
%     'NACA0012_2e4exp'; 'NACA0012_2e4exp'; 'NACA0012_2e4exp'; ...
%     'NACA0012_2e4exp'; 'NACA0012_2e4exp'; 'NACA0012_2e4exp'; ...
%     'NACA0012_2e4exp'; 'NACA0012_2e4exp'; 'NACA0012_2e4exp'; ...
%     'NACA0012_2e4exp'; 'NACA0012_2e4exp'; 'NACA0012_2e4exp'; ...
%     'NACA0012_2e4exp'; 'NACA0012_2e4exp'; 'NACA0012_2e4exp'];


% Lab-scale X-Rotor geometry and operating point.
pitch = 0;  % fixed blade pitch offset [deg]
turbine_count = 1;  % not used below
blade_span_upper = 0.375;  % upper blade length [m]
blade_span_lower = 0.238;  % lower blade length [m]
rho = 1.225;  % air density [kg/m^3]
chord_upper = 0.03*ones(1, length(polar_name(:,1)));  % constant chord of all upper-blade elements [m]
chord_lower = 0.03*ones(1, length(polar_name(:,1)));  % constant chord of all lower-blade elements [m]


n = 2;  % number of blade pairs (2 upper + 2 lower blades)
U = 2.7;  % freestream velocity [m/s]
tsr = 5.55;  % tip-speed ratio lambda at the blade tip [-]
D_x = 0.6;  % tip diameter [m]
A = 0.0612 + 0.13;   % frontal area [m^2]: lower (~0.061) + upper (~0.13) trapezoid of the swept X-shape
n_el_x = 18;  % actuator-line elements per blade
flip_flag = 0;  % 0 = no reversal of the load time series

height_lower = linspace(0.238*cosd(50), 0, n_el_x);  % vertical distance below the root of the 18 lower-blade elements [m], tip -> root (cone 50 deg)
height_upper = linspace(0, 0.375*cosd(30), n_el_x);  % height above the root of the 18 upper-blade elements [m], root -> tip (cone 30 deg)


%% Read file to get Ct, Cp stuff for X-Rotor
% Each call returns over one revolution: cp, ct_x (streamwise), ct_y (lateral) [-], fn, ft = normal and
% tangential force summed over one upper and one lower blade [N], azimuth [deg], alpha = element angle of
% attack [deg] as [azimuth x 36] (18 lower-blade then 18 upper-blade elements).
% Naming: eps<eps/Delta_grid>_d40 = mesh D/40; DS = dynamic stall on; NDS = off; NFC = no flow-curvature
% correction (reading of the folder names).


% path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch%g_eps1/postProcessing/actuatorLineElements/0/', pitch);
% [x_eps1_d40.cp, x_eps1_d40.ct_x, x_eps1_d40.ct_y, x_eps1_d40.fn, x_eps1_d40.ft, x_eps1_d40.azimuth, x_eps1_d40.alpha] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);
% 
% path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch%g_eps2/postProcessing/actuatorLineElements/0/', pitch);
% [x_eps2_d40.cp, x_eps2_d40.ct_x, x_eps2_d40.ct_y, x_eps2_d40.fn, x_eps2_d40.ft, x_eps2_d40.azimuth, x_eps2_d40.alpha] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

% %Dynamic stall
% path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch%g_eps2_DS_NFC/postProcessing/actuatorLineElements/0/', pitch);
% [x_eps2_d40_ds.cp, x_eps2_d40_ds.ct_x, x_eps2_d40_ds.ct_y, x_eps2_d40_ds.fn, x_eps2_d40_ds.ft, x_eps2_d40_ds.azimuth, x_eps2_d40_ds.alpha] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

%Sheldahl polars - No DS
path_loads = sprintf('D:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch%g_eps2_NDS_NFC_Sheldahl_polar/postProcessing/actuatorLineElements/0/', pitch);
[x_eps2_sheldahl_loads.cp, x_eps2_sheldahl_loads.ct_x, x_eps2_sheldahl_loads.ct_y, x_eps2_sheldahl_loads.fn, x_eps2_sheldahl_loads.ft, x_eps2_sheldahl_loads.azimuth, x_eps2_sheldahl_loads.alpha] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);


%Modified polar dynamic stall
path_loads = sprintf('D:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch%g_eps2_DS_NFC_modified_polar/postProcessing/actuatorLineElements/0/', pitch);
[x_eps2_d40_ds_mod.cp, x_eps2_d40_ds_mod.ct_x, x_eps2_d40_ds_mod.ct_y, x_eps2_d40_ds_mod.fn, x_eps2_d40_ds_mod.ft, x_eps2_d40_ds_mod.azimuth, x_eps2_d40_ds_mod.alpha] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

% %X-Rotor D/80 Epsilon 3 pitch 0
% path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch%g_eps3/postProcessing/actuatorLineElements/0/', pitch);
% [x_eps3_d40.cp, x_eps3_d40.ct_x, x_eps3_d40.ct_y, x_eps3_d40.fn, x_eps3_d40.ft, x_eps3_d40.azimuth, x_eps3_d40.alpha] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);
% 
% %X-Rotor D/80 Epsilon 4 pitch 0
% path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch%g_eps4/postProcessing/actuatorLineElements/0/', pitch);
% [x_eps4_d40.cp, x_eps4_d40.ct_x, x_eps4_d40.ct_y, x_eps4_d40.fn, x_eps4_d40.ft, x_eps4_d40.azimuth, x_eps4_d40.alpha] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);
% 
% %X-Rotor D/80 Epsilon 5 pitch 0
% path_loads = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch%g_eps5/postProcessing/actuatorLineElements/0/', pitch);
% [x_eps5_d40.cp, x_eps5_d40.ct_x, x_eps5_d40.ct_y, x_eps5_d40.fn, x_eps5_d40.ft, x_eps5_d40.azimuth, x_eps5_d40.alpha] = calculate_xrotor_performance_parameters(path_loads, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D_x, U, tsr, n, A, n_el_x, flip_flag, pitch);

% %% X-Rotor cactus
% load cactus.mat 
% 
% i = 2;
% j = 5;
% 
% x_cactus.Normal_force = cactus(i,j).NormalForceUpper + cactus(i,j).NormalForceLower;
% x_cactus.Tang_force = cactus(i,j).TangentialForceUpper + cactus(i,j).TangentialForceLower;
% x_cactus.Azimuth = cactus(i,j).Azimuth(1,:);
%% Plotting Force normal and tangential - XRotor
% Normal (top) and tangential (bottom) force vs azimuth theta [deg], normalised by 0.5 rho U^2 A.
% Red with increasing opacity = increasing eps/Delta_grid at D/40, dark dashed = with dynamic stall.
F_non_dim = (0.5*rho*U^2*A);  % normalisation force 0.5 rho U^2 A [N]
Normal_TangForce = figure('position', [0,50, 600, 500],'Renderer','painters');
tcl = tiledlayout(2,1,'TileSpacing', 'tight');

ax1 = nexttile(tcl);

hold on
plot(x_eps1_d40.azimuth, x_eps1_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 1'), color=[195/256, 49/256, 47/256, 0.2])
plot(x_eps2_d40.azimuth, x_eps2_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2'), color=[195/256, 49/256, 47/256, 0.4])
plot(x_eps2_d40_ds.azimuth, x_eps2_d40_ds.fn/F_non_dim, '--', 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2 - DS'), color=[1/256, 49/256, 47/256, 0.6])
% plot(x_eps2_d40_ds_mod.azimuth, x_eps2_d40_ds_mod.fn/F_non_dim, '-*', 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2 - DS - mod'), color=[1/256, 49/256, 47/256, 0.8])
plot(x_eps3_d40.azimuth, x_eps3_d40.fn/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 3'), color=[195/256, 49/256, 47/256, 1])
% plot(x_cactus.Azimuth, x_cactus.Normal_force/F_non_dim, '--','DisplayName', sprintf('CACTUS'), color=colour.pastel_dark_blue)
leg = legend(location='northoutside', NumColumns= 4);
leg.AutoUpdate = 'off';
ylabel('Normal Force $F_N$', Interpreter='latex')
% yticks([-0.8:0.4:0.8])
xticks([0:90:360])
xticklabels([""])
xlim([0, 360])

ax2 = nexttile(tcl);
hold on
plot(x_eps1_d40.azimuth, x_eps1_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 1'), color=[195/256, 49/256, 47/256, 0.2])
plot(x_eps2_d40.azimuth, x_eps2_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2'), color=[195/256, 49/256, 47/256, 0.4])
plot(x_eps2_d40_ds.azimuth, x_eps2_d40_ds.ft/F_non_dim, '--', 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2 - DS'), color=[1/256, 49/256, 47/256, 0.6])
% plot(x_eps2_d40_ds_mod.azimuth, x_eps2_d40_ds_mod.ft/F_non_dim, '-*', 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 2 - DS - mod'), color=[1/256, 49/256, 47/256, 0.8])
plot(x_eps3_d40.azimuth, x_eps3_d40.ft/F_non_dim, 'DisplayName', sprintf('D/40 \\epsilon/\\delta_x = 3'), color=[195/256, 49/256, 47/256, 1])
% plot(x_cactus.Azimuth, x_cactus.Tang_force/F_non_dim, '--','DisplayName', sprintf('CACTUS'), color=colour.pastel_dark_blue)

ylabel('Tangential Force $F_T$', Interpreter='latex')
xlabel('Azimuth \theta [deg]')
% ylim([0, 0.35])
yticks([-0:0.1:0.35])
xticks([0:90:360])
xlim([0, 360])
set(ax1,'TickLabelInterpreter', 'latex')
set(ax2,'TickLabelInterpreter', 'latex')

% exportgraphics(Normal_TangForce, append(path_name,'sensitivity_xrotor.eps'));

%% PLot the thrust force

% Streamwise thrust coefficient C_Tx vs azimuth; the legend gives the revolution-averaged C_Tx and C_Ty.
ThrustForce = figure();
hold on
plot(x_eps1_d40.azimuth, x_eps1_d40.ct_x, 'DisplayName', sprintf('eps1 \\beta = 0, C_{tx} = %g, C_{ty} = %g', round(mean(x_eps1_d40.ct_x),2), round(mean(x_eps1_d40.ct_y),2)))
plot(x_eps2_d40.azimuth, x_eps2_d40.ct_x, '--', 'DisplayName', sprintf('eps2 \\beta = 0, C_{tx} = %g, C_{ty} = %g', round(mean(x_eps2_d40.ct_x),2), round(mean(x_eps2_d40.ct_y),2)))
plot(x_eps2_d40_fc.azimuth, x_eps2_d40_fc.ct_x, '--', 'DisplayName', sprintf('eps2 FC \\beta = 0, C_{tx} = %g, C_{ty} = %g', round(mean(x_eps2_d40_fc.ct_x),2), round(mean(x_eps2_d40_fc.ct_y),2)))
plot(x_eps3_d40.azimuth, x_eps3_d40.ct_x, '--', 'DisplayName', sprintf('eps3 \\beta = 0, C_{tx} = %g, C_{ty} = %g', round(mean(x_eps3_d40.ct_x),2), round(mean(x_eps3_d40.ct_y),2)))
plot(x_eps4_d40.azimuth, x_eps4_d40.ct_x, '--', 'DisplayName', sprintf('eps4 \\beta = 0, C_{tx} = %g, C_{ty} = %g', round(mean(x_eps4_d40.ct_x),2), round(mean(x_eps4_d40.ct_y),2)))
plot(x_eps5_d40.azimuth, x_eps5_d40.ct_x, '--', 'DisplayName', sprintf('eps5 \\beta = 0, C_{tx} = %g, C_{ty} = %g', round(mean(x_eps5_d40.ct_x),2), round(mean(x_eps5_d40.ct_y),2)))


legend()
ylabel('Thrust')
xlabel('Azimuth')
xticks([0:90:360])
xlim([0, 360])

%% Plot the angle of attack

%Accounting for the different azimuthal resolution
% Angle-of-attack maps alpha(theta, Z/D): Z is the vertical distance from the blade root (cross-beam),
% negative along the lower blades and positive along the upper blades; the dashed line Z = 0 separates them.
azimuth = x_eps2_sheldahl_loads.azimuth;  % azimuth vector [deg] of the revolution used
height = [-height_lower, height_upper];  % signed vertical coordinate of all 36 elements [m]

[azimuth, height] = meshgrid(azimuth,height);

%Plotting 
Alpha = figure('position', [50, 50, 950, 350],'renderer','Painters');
tcl = tiledlayout(1,2,'TileSpacing', 'tight', 'Padding','tight');

%XFOIL Re 30K
nexttile(tcl)
%Spanwise variation
% NOTE: flip(alpha,2) reverses the element (column) order before plotting against height = [-height_lower,
% height_upper]. The helper returns alpha as [lower-blade elements 0..17, upper-blade elements 0..17] and assumes
% lower = tip -> root, upper = root -> tip, which already matches 'height' without a flip. With the flip, and if that
% assumption holds, the upper-blade data are drawn at Z < 0 and the lower-blade data at Z > 0 (root still at Z = 0, so
% the map looks plausible but the 'Upper/Lower blades' labels would be swapped). Check against the element ordering of
% the turbinesFoam case before reuse.
alpha = x_eps2_d40_ds_mod.alpha;
alpha = flip(alpha, 2);
h = surf(azimuth', height'/D_x, alpha, 'edgealpha', 0);  % alpha [deg] over azimuth (x) and Z/D (y)
xlim([0,360])
ylim([min(height(:,1))/D_x, 0.6])
shading interp
hold on
z_max = max(max(get(h,'ZData')));  % top of the surface, used to draw the separator line and text above it
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 9)
xticks([0:90:360])
yticks([-0.6:0.2:1])
caxis([-30, 30])  % colour range of alpha [deg]
view(2)
grid on
ylabel('Z/D [-]', Interpreter='latex')
title('XFoil Re 30K', Interpreter='latex', FontSize=12)

%S&K 40K
nexttile(tcl)
%Spanwise variation
alpha = x_eps2_sheldahl_loads.alpha;
alpha = flip(alpha, 2);
h = surf(azimuth', height'/D_x, alpha, 'edgealpha', 0);
xlim([0,360])
ylim([min(height(:,1))/D_x, 0.6])
shading interp
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 9)
xticks([0:90:360])
yticks([-0.6:0.2:1])
yticklabels([])
caxis([-30, 30])
view(2)
title('S and K (1981) Re 40K', Interpreter='latex', FontSize=12)
grid on

xlabel(tcl, 'Azimuth $\theta$ [deg]', Interpreter='latex')
colormap(brewermap(21,'-RdBu'))  % diverging red-blue map, 21 levels
cbar = colorbar('eastoutside');
cbar.Layout.Tile = 'east';
ylabel(cbar,'Angle of attack $\alpha$ [$^\circ$]', 'interpreter', 'latex', 'FontSize', 13)
caxis([-30, 30])

exportgraphics(Alpha, 'figures_sensitivity\angle_of_attack_variation.png', 'Resolution', 600);
