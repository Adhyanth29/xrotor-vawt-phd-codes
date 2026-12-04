% =====================================================================================================
% plot_ALM_windfarm_rotor_performance.m
% PURPOSE: turbine- and farm-level performance figures of A. Giri Ajay, D. De Tavernier, 'Enhancing wake
% recovery in vertical-axis wind farms through blade pitching', J. Renewable Sustainable Energy 18,
% 033302 (2026), doi:10.1063/5.0315056 (JRSE 2026), for the sheared-inflow (ABL) farm of three
% synchronous H-Rotors T1-T3 (D = 160 m, AR = 1, 3 blades, c = 4 m, lambda = 4.5, same RPM for all)
% with pitch beta = -10, 0, +10 deg. The title line below ('CACTUS and ALM') is inherited from another
% script; only ALM (turbinesFoam) data are used.
% PAPER FIGURES (EPS files written to figures_farm/, which must exist):
%   Fig. 9a  rotor_power_thrust.eps              mean C_P and C_T of T1-T3 per pitch case, % vs beta = 0
%   Fig. 9b  farm_density.eps                    farm power density PD_farm [W/m^2], % vs beta = 0
%   Fig. 10  normal_tangential_force_azimuth.eps blade-1 F_N, F_T vs azimuth for T1-T3
%   Fig. 11  angle_of_attack_azimuth.eps         mid-span angle of attack vs azimuth for T1-T3
%   Fig. 13  rotor_power_thrust_local_tsr.eps    Appendix B: T2 at the same local TSR vs same RPM
% The sections after '%% REVIEW PLOTS' were added in response to reviewer 1 (Figs. 10, 11, 13).
%
% INPUTS: turbinesFoam postProcessing output, read from HARD-CODED ABSOLUTE WINDOWS PATHS
%   'D:/ALM-OpenFOAM/Windfarm cases/<case>/postProcessing/...' (edit to your data location).
%   Cases: Improved_H_rotor_3xinf_5Dx3D_pitch{-10,0,10}_ABL (start-time folders 300.0108, 300.033,
%   250.0164 = start time of the last (re)started run) and Review_H_rotor_2xinf_pitch0_ABL (Appendix B).
%   turbines/<t>/turbine<N>.csv : per-turbine time series; read_hrotor_performance_parameters_farm.m takes
%       columns 4, 5, 6 (power, drag/thrust and torque coefficients written by turbinesFoam).
%   actuatorLineElements/<t>/turbine<N>.blade1.element<k>.csv : per-element time series of blade 1
%       (relative velocity, angle of attack, end-effect factor), plus the case polar file
%       system/NACA0021_Re1p5e7 (calculate_hrotor_performance_parameters_farm.m).
%   colour.mat, tud.mat (colour structs).
% Only the second-to-last simulated revolution is kept by the read functions (azimuth theta from
% theta = t U_inf lambda / R, folded to 0..360 deg); mean() over it gives revolution-averaged values.
% COEFFICIENTS (Eq. 6 of JRSE 2026): C_P = P / (0.5 rho A U_inf^3), C_T = T / (0.5 rho A U_inf^2). They
% are read as written by turbinesFoam (not recomputed here), i.e. normalised with the free-stream
% velocity and rotor area set in the case; according to the paper (Sec. III E, Appendix B) the global
% U_inf = 10 m/s is used for every turbine (also for the waked T2, T3).
% DEPENDENCIES: read_hrotor_performance_parameters_farm.m, calculate_hrotor_performance_parameters_farm.m
% (-> read_polar_turbinesfoam.m, interpolate_Cl_Cd.m), hex2rgb.m.
% HOW TO RUN: from this folder, section by section, after adapting the absolute paths.
% =====================================================================================================
%% Script to plot the CACTUS and ALM rotor loads
clear all

load colour
load tud


%% Path to store images for the journal
% Output folder for the paper figures (relative to this folder).
path_name = 'figures_farm/';  % figures are exported here

%% Rotor constants - ALM H-Rotor
% Rotor geometry, operating point and blade discretisation of the farm H-Rotor (JRSE 2026 Sec. II A).
polar_name = 'NACA0021_Re1p5e7';  % Adhyanth H-Rotor  % polar file in <case>/system/ used to recompute Cl, Cd

D = 160;  % rotor diameter D [m]
AR = 1;  % aspect ratio AR = H/D [-]
H = AR*D;  % blade span = rotor height H [m]
A = H*D;  % rotor frontal area A = H*D [m^2]
L = sqrt(A);  % momentum length scale sqrt(A) [m] (not used)
U = 10;  % reference velocity U_inf at the rotor-centre height [m/s]
tsr = 4.5;   % tip-speed ratio lambda of T1 [-] (used for the azimuth conversion)

chord = 4;  % blade chord c [m]

location = 0:20;  % not used in this script
pitch = -10:10:10;  % pitch offsets beta [deg] (overwritten by a scalar in the review sections)

blade_span = H;  % blade span [m] for the element area c*H/n_el
rho = 1.225;  % air density rho [kg/m^3]
n = 3;  % number of blades n
n_el = 100;  % number of actuator-line elements per blade
flip_flag = 0;  % 0: keep the time order of the force series (1 would reverse it)



%% Read ALM file and calculate Ct, Cp, Ft, and Fn for H-Rotor
% -----------------------------------------------------------------------------------------------
% Turbine-level time series for T1-T3 of each pitch case (loop index j = TURBINE number here, not the
% pitch index): cp, ct, cq = power, thrust and torque coefficients [-] over the second-to-last
% revolution, azimuth = blade azimuth theta [deg]. Structs alm_pitchn10 (beta = -10), alm_pitch0,
% alm_pitchp10 (beta = +10), indexed by turbine.
% -----------------------------------------------------------------------------------------------

%Pitch 0
for j = 1:3
    path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch0_ABL/postProcessing/turbines/300.033/');  % Adhyanth H-Rotor  % hard-coded absolute path (beta = 0)
    [alm_pitch0(j).cp, alm_pitch0(j).ct, alm_pitch0(j).cq, alm_pitch0(j).azimuth] = read_hrotor_performance_parameters_farm(path, D, U, tsr, j);
end

%Pitch 10
for j = 1:3
    path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch10_ABL/postProcessing/turbines/250.0164/');  % Adhyanth H-Rotor  % hard-coded absolute path (beta = +10)
    [alm_pitchp10(j).cp, alm_pitchp10(j).ct, alm_pitchp10(j).cq, alm_pitchp10(j).azimuth] = read_hrotor_performance_parameters_farm(path, D, U, tsr, j);
end

%Pitch -10
for j = 1:3
    path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch-10_ABL/postProcessing/turbines/300.0108/');  % Adhyanth H-Rotor  % hard-coded absolute path (beta = -10)
    [alm_pitchn10(j).cp, alm_pitchn10(j).ct, alm_pitchn10(j).cq, alm_pitchn10(j).azimuth] = read_hrotor_performance_parameters_farm(path, D, U, tsr, j);
end


%% Calculate rotor power percentages
% -----------------------------------------------------------------------------------------------
% Revolution-averaged C_P and C_T: matrices power, thrust with rows = turbine T1..T3 and columns =
% pitch case (beta = -10, 0, +10 deg). Change relative to the baseline of the same turbine:
%   rotor_percentages_X(i, j) = 100 * (X(i, j) - X(i, beta = 0)) / X(i, beta = 0)  [%].
% -----------------------------------------------------------------------------------------------
%Group all parameters to be shown in bar graph
turbine = ["Turbine 1"; "Turbine 2"; "Turbine 3"];  % bar-group labels

t1_cp = [mean(alm_pitchn10(1).cp), mean(alm_pitch0(1).cp), mean(alm_pitchp10(1).cp)];  % mean C_P of T1 for beta = -10, 0, +10 deg
t2_cp = [mean(alm_pitchn10(2).cp), mean(alm_pitch0(2).cp), mean(alm_pitchp10(2).cp)];
t3_cp = [mean(alm_pitchn10(3).cp), mean(alm_pitch0(3).cp), mean(alm_pitchp10(3).cp)];

t1_ct = [mean(alm_pitchn10(1).ct), mean(alm_pitch0(1).ct), mean(alm_pitchp10(1).ct)];  % mean C_T of T1 for beta = -10, 0, +10 deg
t2_ct = [mean(alm_pitchn10(2).ct), mean(alm_pitch0(2).ct), mean(alm_pitchp10(2).ct)];
t3_ct = [mean(alm_pitchn10(3).ct), mean(alm_pitch0(3).ct), mean(alm_pitchp10(3).ct)];

power = [t1_cp; t2_cp; t3_cp];  % C_P matrix: rows T1..T3, columns beta = -10, 0, +10
thrust = [t1_ct; t2_ct; t3_ct];  % C_T matrix, same layout

colors_bar = [  % one colour per pitch case
    colour.orange;
    colour.black;
    tud.cyan;];

rotor_percentages_power = zeros(size(power));
rotor_percentages_thrust = zeros(size(thrust));

for i = 1:3
    for j = 1:3
        rotor_percentages_power(i,j) = (power(i,j) - power(i,2))/power(i,2)*100;  % percent change of C_P w.r.t. beta = 0
        rotor_percentages_thrust(i,j) = (thrust(i,j) - thrust(i,2))/thrust(i,2)*100;  % percent change of C_T w.r.t. beta = 0
    end
end

%% Plotting the power & thrust of each turbine - bar chart
% -----------------------------------------------------------------------------------------------
% Fig. 9a of JRSE 2026: grouped bars of mean C_P (top) and C_T (bottom) per turbine and pitch case
% (orange -10, black 0, cyan +10 deg). Labels above the pitched bars: % change w.r.t. beta = 0
% (C_P: green = gain, red = loss shown as absolute value; C_T: all green, signed).
% -----------------------------------------------------------------------------------------------
%Plot begins here
TurbinePowerThrustBar = figure('position',[200,200,450,450],'renderer','painters');

tcl = tiledlayout(2,1, TileSpacing="tight", Padding="compact");
%Power
ax1 = nexttile(tcl);
b = bar(turbine, power);

Leg = legend('$\beta=-10^\circ$', '$\beta=0^\circ$', '$\beta=10^\circ$','location', 'northoutside' ,'orientation', 'horizontal', 'NumColumns', 3, 'interpreter', 'latex', FontSize=10);
Leg.AutoUpdate = 'off';

% Apply custom colors to each group
for k = 1:numel(b)
    b(k).FaceColor = colors_bar(k,:);
    b(k).EdgeColor = 'none'; % Remove the edge color
end

ylabel('$C_P$ [-]', 'interpreter', 'latex', FontSize=10)
xticklabels("")
ylim([0, 0.6])
set(gca,'XGrid','off','YGrid','on')

% --- For the power subplot ---
for k = 1:numel(b)
    xPos = b(k).XEndPoints;
    yPos = b(k).YEndPoints;
    labels = b(k).YData; % same as yPos, but good to keep in case of scaling
    for i = 1:length(xPos)
        if k~=2  % no label on the baseline (beta = 0) bars
            if rotor_percentages_power(i,k) > 0
            text(xPos(i), yPos(i), sprintf('%.0f%%', rotor_percentages_power(i,k)), ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', ...
                'FontSize', 10, ...
                'Color', colour.pastel_green);
            else
                text(xPos(i), yPos(i), sprintf('%.0f%%', abs(rotor_percentages_power(i,k))), ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', ...
                'FontSize', 10, ...
                'Color', colour.red);
            end
        end
    end
end

%Thrust
ax2 = nexttile(tcl);
b = bar(turbine, thrust);

% Apply custom colors to each group
for k = 1:numel(b)
    b(k).FaceColor = colors_bar(k,:);
    b(k).EdgeColor = 'none'; % Remove the edge color
end

ylabel('$C_T$ [-]', 'interpreter', 'latex', FontSize=10)
% xticklabels("Turbine 1", "Turbine 2", "Turbine 3")
ylim([0, 0.9])
set(gca,'XGrid','off','YGrid','on')

% --- For the thrust subplot ---
for k = 1:numel(b)
    xPos = b(k).XEndPoints;
    yPos = b(k).YEndPoints;
    labels = b(k).YData; % same as yPos, but good to keep in case of scaling
    for i = 1:length(xPos)
        if k~=2
            text(xPos(i), yPos(i), sprintf('%.0f%%', rotor_percentages_thrust(i,k)), ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', ...
                'FontSize', 10, ...
                'Color', colour.pastel_green);
        end
    end
end

exportgraphics(TurbinePowerThrustBar, append(path_name,'rotor_power_thrust.eps'));
%% Calculating power density
% -----------------------------------------------------------------------------------------------
% Farm power density PD_farm (JRSE 2026 Sec. III E, Fig. 9b): mean dimensional power of each turbine
% P = C_P * 0.5 rho A U_inf^3 [W]; farm power = simulated row plus the two adjacent (cyclic) rows,
% i.e. 3 x (P_T1 + P_T2 + P_T3); farm area = 7D x 11D = 1.97 km^2 (A_farm in the paper). The 7D and
% 11D are consistent with three rows at 3D lateral spacing (2*3D + D) and three turbines at 5D
% streamwise spacing (2*5D + D).
% -----------------------------------------------------------------------------------------------

t1_power = 0.5*rho*A*U^3*[mean(alm_pitchn10(1).cp), mean(alm_pitch0(1).cp), mean(alm_pitchp10(1).cp)];  % mean power of T1 [W] for beta = -10, 0, +10
t2_power = 0.5*rho*A*U^3*[mean(alm_pitchn10(2).cp), mean(alm_pitch0(2).cp), mean(alm_pitchp10(2).cp)];  % T2 [W]
t3_power = 0.5*rho*A*U^3*[mean(alm_pitchn10(3).cp), mean(alm_pitch0(3).cp), mean(alm_pitchp10(3).cp)];  % T3 [W]

farm_area = 7*11*D^2;  % farm area 7D x 11D [m^2] (= 1.97 km^2)


farm_power = 3*(t1_power + t2_power + t3_power);  % three rows of three turbines [W]

farm_power_density = farm_power/farm_area;  % PD_farm [W/m^2]

farm_density_percentage = 100*[(farm_power_density(1) - farm_power_density(2))/farm_power_density(2), nan, (farm_power_density(3) - farm_power_density(2))/farm_power_density(2)];  % percent change of PD_farm w.r.t. beta = 0 (NaN for the baseline)

%% Plot wind-farm power density
% -----------------------------------------------------------------------------------------------
% Fig. 9b of JRSE 2026: bar chart of PD_farm [W/m^2] per pitch case, with the % change w.r.t.
% beta = 0 above the pitched cases.
% -----------------------------------------------------------------------------------------------

pitch_case = ["\beta = -10^\circ", "\beta = 0^\circ", "\beta = 10^\circ"];

FarmPowerDensity = figure('position',[200,200,300,450],'renderer','painters');

b = bar(pitch_case, farm_power_density);

ylabel('$PD_{farm} \, \, [Wm^{-2}]$', 'interpreter', 'latex', FontSize=12)

%Adjust colour for each element
colors_bar = [
    hex2rgb(colour.orange);
    hex2rgb(colour.black);
    hex2rgb(tud.cyan)
];

b.FaceColor = 'flat';
b.CData = colors_bar;
b.EdgeColor = "none";
b.BarWidth = 0.6;

% Add text labels above each bar
xPos = b.XEndPoints;  % X positions of bar tops
yPos = b.YEndPoints;  % Y positions of bar tops
for i = 1:length(yPos)
    if i~=2
    text(xPos(i), yPos(i), sprintf('%.0f%%', farm_density_percentage(i)), ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 10, ...
        'Color', colour.pastel_green);
    end
end
set(gca,'XGrid','off','YGrid','on')
exportgraphics(FarmPowerDensity, append(path_name,'farm_density.eps'));


%% REVIEW PLOTS %% 
% ===============================================================================================
% Sections added after the review of JRSE 2026 (Figs. 10, 11 and 13 / Appendix B).
% ===============================================================================================

%These plots are done after the reviewer #1 requested the following:
% 1. Blade aerodynamics - normal and tangential force vs azimuth, and angle of attack
% of the blades
% 2. Simulation with the rotors operating at the same local tip-speed ratio


%% Read the actuator line element file, and evaluate blade forces and angle of attack
% -----------------------------------------------------------------------------------------------
% Blade-1 normal and tangential force F_N, F_T [N, summed over the span] and mid-span angle of attack
% alpha [deg] vs azimuth for T1-T3 (j = turbine number). calculate_hrotor_performance_parameters_farm.m
% recomputes the forces from the turbinesFoam element output: Cl, Cd interpolated from the input polar
% at the element alpha, Cl multiplied by the turbinesFoam end-effect factor,
% L, Dr = 0.5 rho (c H/n_el) V_rel^2 Cl, Cd per element, then
%   F_N = L cos(alpha - beta) + Dr sin(alpha - beta),   F_T = L sin(alpha - beta) - Dr cos(alpha - beta),
% summed over the n_el elements; second-to-last revolution only. azimuth_new = theta [deg].
% -----------------------------------------------------------------------------------------------

%Pitch 0
pitch = 0;  % blade pitch beta [deg] passed to the force projection
for j = 1:3 %To cycle through the turbines
    path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch0_ABL/postProcessing/actuatorLineElements/300.033/');  % hard-coded absolute path
    [alm_pitch0(j).fn, alm_pitch0(j).ft, alm_pitch0(j).alpha, alm_pitch0(j).azimuth_new] = calculate_hrotor_performance_parameters_farm(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch, j);
end

%Pitch 10
pitch = 10;  % blade pitch beta [deg]
for j = 1:3 %To cycle through the turbines
    path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch10_ABL/postProcessing/actuatorLineElements/250.0164/');
    [alm_pitchp10(j).fn, alm_pitchp10(j).ft, alm_pitchp10(j).alpha, alm_pitchp10(j).azimuth_new] = calculate_hrotor_performance_parameters_farm(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch, j);
    % NOTE: for beta = +10 deg the force and alpha series are circularly shifted by half their length
    % (about 180 deg of azimuth), presumably to align the blade-1 azimuth reference of this run (started
    % from t = 250.0164 s) with the other two cases; the reason is not documented in the code.
    alm_pitchp10(j).fn = circshift(alm_pitchp10(j).fn, floor(length(alm_pitchp10(j).fn)/2));
    alm_pitchp10(j).ft = circshift(alm_pitchp10(j).ft, floor(length(alm_pitchp10(j).ft)/2));
    alm_pitchp10(j).alpha = circshift(alm_pitchp10(j).alpha, floor(length(alm_pitchp10(j).alpha)/2));
end

%Pitch -10
pitch = -10;  % blade pitch beta [deg]
for j = 1:3 %To cycle through the turbines
    path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch-10_ABL/postProcessing/actuatorLineElements/300.0108/');
    [alm_pitchn10(j).fn, alm_pitchn10(j).ft, alm_pitchn10(j).alpha, alm_pitchn10(j).azimuth_new] = calculate_hrotor_performance_parameters_farm(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch, j);
end


%% Plot the normal and tangential forces
% -----------------------------------------------------------------------------------------------
% Fig. 10 of JRSE 2026: F_N (top row) and F_T (bottom row) of one blade normalised by
% 0.5 rho A U_inf^2 (A = rotor frontal area), vs azimuth theta; columns = T1, T2, T3.
% -----------------------------------------------------------------------------------------------
NormalTangentialForceAzimuth = figure('position',[200,200,900,400],'renderer','painters');
F_non_dim = (0.5*rho*U^2*A);  % force normalisation 0.5 rho U_inf^2 A [N]
tcl = tiledlayout(2,3, TileSpacing="compact", Padding="none");

% Top row: normal force (the existing comment 'Power' refers to this row).
%Power
for j = 1:3
    nexttile(tcl);
    hold on
    plot(alm_pitchn10(j).azimuth_new, alm_pitchn10(j).fn/F_non_dim, color = colour.orange, DisplayName='$\beta$ = $-10^\circ$', LineWidth=1.2)
    plot(alm_pitch0(j).azimuth_new, alm_pitch0(j).fn/F_non_dim, color = colour.black, DisplayName='$\beta$ = $0^\circ$', LineWidth=1.2)
    plot(alm_pitchp10(j).azimuth_new, alm_pitchp10(j).fn/F_non_dim, color = tud.cyan, DisplayName='$\beta$ = $10^\circ$', LineWidth=1.2)
    ylim([-1, 1])
    xlim([0, 360])
    xticks([0:90:360])
    xticklabels("")
    yticks([-1:0.5:1])
    if j ==1
        ylabel('$\frac{F_N}{0.5 \rho A U^2_{\infty}}$ [-]', 'interpreter', 'latex', FontSize=16)
    else
        yticklabels("")
    end
    grid on
    box on
end


% Bottom row: tangential force (the existing comment 'Thrust' refers to this row).
%Thrust
for j = 1:3
    nexttile(tcl);
    hold on
    plot(alm_pitchn10(j).azimuth_new, alm_pitchn10(j).ft/F_non_dim, color = colour.orange, DisplayName='$\beta$ = $-10^\circ$', LineWidth=1.2)
    plot(alm_pitch0(j).azimuth_new, alm_pitch0(j).ft/F_non_dim, color = colour.black, DisplayName='$\beta$ = $0^\circ$', LineWidth=1.2)
    plot(alm_pitchp10(j).azimuth_new, alm_pitchp10(j).ft/F_non_dim, color = tud.cyan, DisplayName='$\beta$ = $10^\circ$', LineWidth=1.2)
    ylim([-0.1, 0.2])
    xlim([0, 360])
    xticks([0:90:360])
    yticks([-0.2:0.1:0.2])
    if j ==1
        ylabel('$\frac{F_T}{0.5 \rho A U^2_{\infty}}$ [-]', 'interpreter', 'latex', FontSize=16)
    else
        yticklabels([""])
    end
    xlabel(sprintf("Turbine %g", j), 'interpreter', 'latex', 'fontsize', 12)
    grid on
    box on
end
L = legend('NumColumns', 3, 'interpreter', 'latex', 'fontsize', 12);
L.Layout.Tile = 'north';
xlabel(tcl, 'Azimuth $\theta$ [$^\circ$]', 'interpreter', 'latex', 'fontsize', 12 )

exportgraphics(NormalTangentialForceAzimuth, append(path_name,'normal_tangential_force_azimuth.eps'));



% Commented-out alternative: angle of attack read directly from the actuatorLines output.
% %% Read ALM blade file to get the angles of attack
% 
% %Pitch 0
% for j = 1:3
%     path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch0_ABL/postProcessing/actuatorLines/300.033/');  % Adhyanth H-Rotor
%     [alm_pitch0(j).alpha, alm_pitch0(j).rel_vel, alm_pitch0(j).azimuth_blade] = read_hrotor_blades_performance_parameters_farm(path, D, U, tsr, j);
% end
% 
% %Pitch 10
% for j = 1:3
%     path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch10_ABL/postProcessing/actuatorLines/250.0164/');  % Adhyanth H-Rotor
%     [alm_pitchp10(j).alpha, alm_pitchp10(j).rel_vel, alm_pitchp10(j).azimuth_blade] = read_hrotor_blades_performance_parameters_farm(path, D, U, tsr, j);
% end
% 
% %Pitch -10
% for j = 1:3
%     path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch-10_ABL/postProcessing/actuatorLines/300.0108/');  % Adhyanth H-Rotor
%     [alm_pitchn10(j).alpha, alm_pitchn10(j).rel_vel, alm_pitchn10(j).azimuth_blade] = read_hrotor_blades_performance_parameters_farm(path, D, U, tsr, j);
% end



%% Plot angle of attack of the blade vs azimuth
% -----------------------------------------------------------------------------------------------
% Fig. 11 of JRSE 2026: mid-span (element floor(n_el/2)) angle of attack alpha vs azimuth for T1-T3;
% dashed grey line: static stall angle 22 deg of the polar.
% -----------------------------------------------------------------------------------------------

AngleofAttackAzimuth = figure('position',[200,200,650,250],'renderer','painters');

tcl = tiledlayout(1,3, TileSpacing="tight", Padding="compact");

%Angle of attack
for j = 1:3
    nexttile(tcl);
    hold on
    plot(alm_pitchn10(j).azimuth_new, alm_pitchn10(j).alpha, color = colour.orange, DisplayName='$\beta$ = $-10^\circ$', LineWidth=1.2)
    plot(alm_pitch0(j).azimuth_new, alm_pitch0(j).alpha, color = colour.black, DisplayName='$\beta$ = $0^\circ$', LineWidth=1.2)
    plot(alm_pitchp10(j).azimuth_new, alm_pitchp10(j).alpha, color = tud.cyan, DisplayName='$\beta$ = $10^\circ$', LineWidth=1.2)
    yline(22, '--', color = colour.grey, LineWidth= 1, HandleVisibility='off');  % static stall angle 22 deg
    ylim([-20, 30])
    xlim([0, 360])
    xticks([0:90:360])
    yticks([-20:10:30])
    if j ==1
        ylabel('Angle of attack $\alpha$ [$^\circ$]', 'interpreter', 'latex', FontSize=12)
    else
        yticklabels([""])
    end
    xlabel(sprintf("Turbine %g", j), 'interpreter', 'latex', 'fontsize', 12)
    grid on
    box on
end
L = legend('NumColumns', 3, 'interpreter', 'latex', 'fontsize', 12);
L.Layout.Tile = 'north';
xlabel(tcl, 'Azimuth $\theta$ [$^\circ$]', 'interpreter', 'latex', 'fontsize', 12 )

exportgraphics(AngleofAttackAzimuth, append(path_name,'angle_of_attack_azimuth.eps'));



%% Read ALM file and calculate Ct, Cp for H-Rotor
% -----------------------------------------------------------------------------------------------
% Appendix B / Fig. 13 of JRSE 2026: case Review_H_rotor_2xinf_pitch0_ABL (beta = 0). tsr(j) only
% enters the azimuth conversion theta = t U_inf lambda / R used to select the second-to-last
% revolution: T1 at lambda = 4.5, T2 at global lambda = 3.05 (= same local TSR 4.5 as T1). The third
% entry reads turbine3.csv of the same case with lambda = 4.5 and is labelled 'Turbine 2 - RPM'.
% NOTE: the paper describes this case as two turbines and takes 'Turbine 2 - RPM' from the baseline
% of Fig. 9; check what turbine3.csv of this case contains. Overwrites alm_pitch0(1:3) from above.
% -----------------------------------------------------------------------------------------------

tsr = [4.5, 3.05, 4.5];  % TSR per turbine entry, used only for the azimuth conversion
%Pitch 0
for j = 1:3
    path = sprintf('D:/ALM-OpenFOAM/Windfarm cases/Review_H_rotor_2xinf_pitch0_ABL/postProcessing/turbines/250.0164/');  % Adhyanth H-Rotor  % hard-coded absolute path
    [alm_pitch0(j).cp, alm_pitch0(j).ct, alm_pitch0(j).cq, alm_pitch0(j).azimuth] = read_hrotor_performance_parameters_farm(path, D, U, tsr(j), j);
end

%% Calculate rotor power percentages - Review
% Mean C_P and C_T of the three bars of Fig. 13 (one series, so no % labels; loop commented out).
%Group all parameters to be shown in bar graph
turbine = ["Turbine 1"; "Turbine 2 - TSR"; "Turbine 2 - RPM"];  % bar labels of Fig. 13

t1_cp = [mean(alm_pitch0(1).cp)];
t2_cp = [mean(alm_pitch0(2).cp)];
t3_cp = [mean(alm_pitch0(3).cp)];

t1_ct = [mean(alm_pitch0(1).ct)];
t2_ct = [mean(alm_pitch0(2).ct)];
t3_ct = [mean(alm_pitch0(3).ct)];

power = [t1_cp; t2_cp; t3_cp];  % mean C_P of the three entries
thrust = [t1_ct; t2_ct; t3_ct];  % mean C_T of the three entries

colors_bar = [
    colour.orange;
    colour.black;
    tud.cyan;];

rotor_percentages_power = zeros(size(power));
rotor_percentages_thrust = zeros(size(thrust));

% for i = 1:3
%     for j = 1:3
%         rotor_percentages_power(i,j) = (power(i,j) - power(i,2))/power(i,2)*100;
%         rotor_percentages_thrust(i,j) = (thrust(i,j) - thrust(i,2))/thrust(i,2)*100;
%     end
% end

%% Plotting the power & thrust of each turbine - bar chart - Review
% -----------------------------------------------------------------------------------------------
% Fig. 13 of JRSE 2026: C_P (top) and C_T (bottom) of T1, T2 at the same local TSR, T2 at the same RPM.
% -----------------------------------------------------------------------------------------------
%Plot begins here
TurbinePowerThrustBarReview = figure('position',[200,200,200,450],'renderer','painters');

tcl = tiledlayout(2,1, TileSpacing="tight", Padding="compact");
%Power
ax1 = nexttile(tcl);
b = bar(turbine, power);

% Leg = legend('$\beta=-10^\circ$', '$\beta=0^\circ$', '$\beta=10^\circ$','location', 'northoutside' ,'orientation', 'horizontal', 'NumColumns', 3, 'interpreter', 'latex', FontSize=10);
% Leg.AutoUpdate = 'off';

% Apply custom colors to each group
for k = 1:numel(b)
    b(k).FaceColor = colors_bar(k+1,:);
    b(k).EdgeColor = 'none'; % Remove the edge color
end

ylabel('$C_P$ [-]', 'interpreter', 'latex', FontSize=10)
xticklabels("")
ylim([0, 0.6])
set(gca,'XGrid','off','YGrid','on')

% --- For the power subplot ---
for k = 1:numel(b)
    xPos = b(k).XEndPoints;
    yPos = b(k).YEndPoints;
    labels = b(k).YData; % same as yPos, but good to keep in case of scaling
    % for i = 1:length(xPos)
    %     if k~=1
    %         if rotor_percentages_power(i,k) > 0
    %         text(xPos(i), yPos(i), sprintf('%.0f%%', rotor_percentages_power(i,k)), ...
    %             'HorizontalAlignment', 'center', ...
    %             'VerticalAlignment', 'bottom', ...
    %             'FontSize', 10, ...
    %             'Color', colour.pastel_green);
    %         else
    %             text(xPos(i), yPos(i), sprintf('%.0f%%', abs(rotor_percentages_power(i,k))), ...
    %             'HorizontalAlignment', 'center', ...
    %             'VerticalAlignment', 'bottom', ...
    %             'FontSize', 10, ...
    %             'Color', colour.red);
    %         end
    %     end
    % end
end

%Thrust
ax2 = nexttile(tcl);
b = bar(turbine, thrust);

% Apply custom colors to each group
for k = 1:numel(b)
    b(k).FaceColor = colors_bar(k+1,:);
    b(k).EdgeColor = 'none'; % Remove the edge color
end

ylabel('$C_T$ [-]', 'interpreter', 'latex', FontSize=10)
% xticklabels("Turbine 1", "Turbine 2", "Turbine 3")
ylim([0, 0.9])
set(gca,'XGrid','off','YGrid','on')

% --- For the thrust subplot ---
for k = 1:numel(b)
    xPos = b(k).XEndPoints;
    yPos = b(k).YEndPoints;
    labels = b(k).YData; % same as yPos, but good to keep in case of scaling
    % for i = 1:length(xPos)
    %     if k~=2
    %         text(xPos(i), yPos(i), sprintf('%.0f%%', rotor_percentages_thrust(i,k)), ...
    %             'HorizontalAlignment', 'center', ...
    %             'VerticalAlignment', 'bottom', ...
    %             'FontSize', 10, ...
    %             'Color', colour.pastel_green);
    %     end
    % end
end

exportgraphics(TurbinePowerThrustBarReview, append(path_name,'rotor_power_thrust_local_tsr.eps'));



