% test_bound_trailing_vort_dynamic_stall.m
%
% Sensitivity study of the CACTUS setup for the scaled X-Rotor (beta = 0) in A. Giri Ajay, D. Bensason,
% D. De Tavernier, Wind Energ. Sci. 10, 1829-1847 (2025), Appendix A: influence of the bound/trailing vortex
% core size, the Leishman-Beddoes (LB) dynamic stall model, the airfoil polars (Reynolds number, XFOIL Ncrit,
% Sheldahl & Klimas data, artificially increased C_l/C_d) and the azimuthal discretisation, on the flowfield and
% the blade loads.
%
% Sections and figures (to figures_publication/):
%   * u/U_inf at theta = 0 on X/D = -0.27, 0.067, 0.27, 0.43: CACTUS default (no DS) / LB dynamic stall /
%     increased C_l and C_d / PIV  -> Fig. A1 (vel_contour_sensitivity_azimuth_0_updated.pdf)
%   * u/U_inf at theta = 0: final setup (DS, XFOIL Re 80k Ncrit 4, core 100 %) / core size 10 % / PIV
%     -> Fig. A4 (vel_contour_core_size_sensitivity_azimuth_0_updated.pdf)
%   * omega_x*D/U_inf at theta = 0, 45, 90, 135 for five cases (export commented out; not in the paper)
%   * Blade-integrated F_n (solid) and F_t (dashed) vs azimuth for core size 100 / 50 / 10 %
%     -> Fig. A2 (integrated_forces_sensitivity_updated.eps)
%   * Spanwise F_n(theta, span) for core size 100 / 50 / 10 % -> Fig. A3 (spanwise_distribution_sensitivity_updated.pdf)
% Fig. A5 (convergence) is produced by plot_convergence.m.
%
% Case naming (CACTUS output folders, from folder names and the plot labels in this script):
%   low_resolution_flowfield_fine_phases   - 'default': no dynamic stall, 144 azimuthal steps/rev
%   *_90_trailing_vortices, *_75p_bound_trailing_vortices - runs with a modified trailing / bound+trailing vortex
%                                            setting (90 % / 75 %). The original script title says vortex
%                                            'strengths', the paper (Appendix A) speaks of the vortex CORE size;
%                                            presumably the CACTUS core-radius factors (VCRFB bound, VCRFT trailing)
%                                            were changed - confirm with the CACTUS input files of these runs.
%   *_dynamic_stall, *_DS                  - LB dynamic stall on
%   *_72_theta                             - 72 azimuthal steps per revolution
%   *_80k_Re / _N7 / _N4                   - XFOIL polars at Re = 80k with Ncrit = 8 (per a commented legend) / 7 / 4
%   *_80k_SK                               - Sheldahl & Klimas (1981) polars at Re = 80k
%   *_N4_75p / _50p / _25p / _10p          - final polars with the bound and trailing vortex core size reduced to
%                                            75/50/25/10 % of the default (paper: constant-core model, core = 100 %
%                                            of the chord-to-radius ratio c/R, i.e. of the chord in CACTUS' lengths
%                                            normalised by R; Table 1: 'fraction of local chord = 1')
% Flowfield folders (data_CACTUS_discrete*/CACTUS_3D_azimuth_<theta>_pitch_<beta>.mat): struct CACTUS_3D with
% meshgrid x, y, z [m], INDUCED velocity U, V, W [m/s] (u = U_inf + U) and vorticity vortx, vorty, vortz [1/s],
% made by convert_CACTUS_csv_mat.m / create_CACTUS_field_data_structures.m.
% PIV: Experimental_data_DBensason/Stitched_flow_fields_share/Phase_<theta>_x_<x mm>.txt (801 x 801 points).
% NOTE: HARD-CODED ABSOLUTE PATHS: CACTUS element data on drive O:\CACTUS_data\..., and the WES 2024
% model-comparison data structures (cener_snappy.mat, qblade.mat) under C:\Users\...\Comparison of aerodynamic
% models\data_structures\. Adapt them before running.
% Coordinates: origin at the cross-beam centre, X downstream, Y lateral (Y > 0 windward), Z up; lengths / D.
% Dependencies: create_XROTOR_3D.m, ReadCACTUSFile.m, brewermap.m (File Exchange). Run section by section.
%% Script to test different bound and trailing vortex strengths and with the dynamic stall.

clear all

%% Load the colour stuff

load colour.mat
load tud.mat

%% Load constants
D = 1.5;  % rotor diameter at the blade tips [m]
U = 4;  % freestream velocity U_inf [m/s]
chord = 0.075;  % blade chord c [m]
time_step = 144;  % time steps per revolution (not used in this script)
phase_list = 0:45:135;  % phase-locked azimuths theta of the PIV [deg]
pitch_list = -10:10:10;  % pitch offsets beta of the upper blades [deg]
tsr = 4;  % tip-speed ratio lambda at the tips [-]
rev = 9; %We are taking the values from the 9th revolution. 

%% Loading the planes conducted in the experiments
% PIV plane positions; x_planes/1000/D = X/D = -0.267, 0.067, 0.267, 0.433.
x_planes = [-400, 100, 400, 650];    % This is in mm (which should be converted as and when required)
% lateral positions y/R (not used)
yslice_list = -2:0.25:2;  %As a function of R

%% Path for figures
path_figures = 'figures_publication/';

%% Currently only analysing pitch 0
% Index of beta = 0 in pitch_list; the whole sensitivity study is for the non-pitched case.
pitch_search  = find(pitch_list == 0);

%% Create the geometry render of the X-Rotor
tower_height = 1.5;
tower_diameter = 0.05;

%% Isometric plots- velocity contours
% Fig. A1 of WES 2025: u/U_inf at theta = 0 (phase_search = 1 only) on the four PIV planes, four tiles:
% CACTUS default (no dynamic stall) / CACTUS with LB dynamic stall (final setup) / CACTUS with C_l and C_d
% artificially increased (by 15 % per the paper) / PIV.

for phase_search = 1

IsometricVelocityContour = figure('position', [50, 100, 600, 500], 'renderer','OpenGL');
tcl = tiledlayout(4,1,'tilespacing','none', Padding='tight');

x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.0075,0.0075], [0.0075,0.0075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

%CACTUS - default
ax1 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    % Default case: no dynamic stall. u/U_inf = U/U_inf + 1 since U is the induced velocity.
    file = sprintf('data_CACTUS_discrete/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vel = cactus.U/U+1;  % Adding 1 to give us the streamwise velocity from induced velocity
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vel, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    % Dashed outline of the rotor's projected frontal area on this plane (units of D): Y/D from root radius 1/6
    % to tip radius 0.5; Z/D = 1*cos(30 deg)/1.5 (upper tips) and -0.65*cos(50 deg)/1.5 (lower tips).
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end
grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
clim([0.2, 1.1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS - default';
text(0, 0, 1.25, txt, Rotation=-12);



%CACTUS - dynamic stall
ax2 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    % LB dynamic stall case (same data as the final setup used in the paper figures).
    file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vel = cactus.U/U+1;  % Adding 1 to give us the streamwise velocity from induced velocity
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vel, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end
grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
clim([0.2, 1.1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS - LB dynamic stall';
text(0, 0, 1.25, txt, Rotation=-12);

%CACTUS - high cl_cd
ax3 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    % Increased C_l and C_d case.
    file = sprintf('data_CACTUS_discrete_cl_cd/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vel = cactus.U/U+1;  % Adding 1 to give us the streamwise velocity from induced velocity
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vel, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end
grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
clim([0.2, 1.1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS - increased Cl Cd';
text(0, 0, 1.25, txt, Rotation=-12);

%Experiment
% PIV tile. Columns: 1-3 x, y, z (plotted /2 on X/D axes, i.e. stored in units of R), 4 u/U_inf.
ax4 = nexttile(tcl);
folder_exp = 'Experimental_data_DBensason/Stitched_flow_fields_share/';
for planes = 1:length(x_planes)
        file_exp = sprintf('Phase_%g_x_%g.txt', phase_list(phase_search), x_planes(planes));
        exp = readmatrix(fullfile(folder_exp,file_exp));
        x_exp = exp(:,1);
        y_exp = exp(:,2);
        z_exp = exp(:,3);
        U_exp = exp(:,4);
        xr = reshape(x_exp,[801 801]);
        yr = reshape(y_exp,[801 801]);
        zr = reshape(z_exp,[801 801]);
        Uxr = reshape(U_exp,[801 801]);

        surf(xr/2,yr/2,zr/2,Uxr,'EdgeColor','none')  % coordinates in units of D; colour = u/U_inf
        hold on

        plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25) 
end
grid off
box on
txt = 'Exp';
text(0, 0, 1.25, txt, Rotation=-12);
xlabel('X/D [-]', interpreter = 'latex', FontSize=11)
label_h = ylabel('Y/D [-]', interpreter = 'latex', FontSize=11);
label_h.Position(1) = 0.52; % change horizontal position of ylabel
label_h.Position(2) = 0; % change vertical position of ylabel
label_h.Position(3) = -0.78;
zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
daspect([0.15 1 1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels([-0.27, 0.067, 0.27, 0.43])
clim([0.2, 1.1])
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);
shading interp

a = 11;
cmp = jet(a);
colormap(cmp)

if phase_search == 1
    cbar = colorbar('eastoutside');
    cbar.Layout.Tile = 'east';
    colorbarpos=cbar.Position;
    %colorbarpos(3)=colorbarpos(3)*3.75;
    colorbarpos(1) = 0.77;
    colorbarpos(2) = 0.4;
    %colorbarpos(4)=colorbarpos(4)*0.3;
    ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
    set(cbar,'Position',colorbarpos);
    clim([0.2, 1.1])
end

set(ax1,'TickLabelInterpreter', 'latex', fontsize = 10)
set(ax2,'TickLabelInterpreter', 'latex', fontsize = 10)
% zlabel(tcl, 'Z/D [-]', interpreter = 'latex', FontSize=11)

exportgraphics(IsometricVelocityContour, sprintf(append(path_figures,'vel_contour_sensitivity_azimuth_%g_updated.pdf'),phase_list(phase_search)), 'Resolution', 600);
end


%% Isometric plots- velocity contours - core size sensitivity
% Fig. A4 of WES 2025: u/U_inf at theta = 0, three tiles: final setup (XFOIL Re 80k, Ncrit 4, DS, vortex core
% 100 % of c/R; labelled 'XFOIL Re = 80K Ncrit = 4') / vortex core size reduced to 10 % / PIV.

for phase_search = 1

IsometricVelocityContourCoreSensitivity = figure('position', [50, 100, 600, 600], 'renderer','OpenGL');
tcl = tiledlayout(3,1,'tilespacing','none', Padding='tight');

x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.0075,0.0075], [0.0075,0.0075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

%CACTUS - default
ax1 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vel = cactus.U/U+1;  % Adding 1 to give us the streamwise velocity from induced velocity
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vel, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end
grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
clim([0.2, 1.1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'XFOIL Re = 80K Ncrit = 4';
text(0, 0, 1.25, txt, Rotation=-12);

%CACTUS - 10% bound and trailing
ax2 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    % Bound and trailing vortex core size reduced to 10 % of the default (with dynamic stall).
    file = sprintf('data_CACTUS_discrete_dynamic_stall_10_bound_trailing/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vel = cactus.U/U+1;  % Adding 1 to give us the streamwise velocity from induced velocity
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vel, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end
grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
clim([0.2, 1.1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'XFOIL Re = 80K Ncrit = 4 - 10%';
text(0, 0, 1.25, txt, Rotation=-12);

%Experiment
ax3 = nexttile(tcl);
folder_exp = 'Experimental_data_DBensason/Stitched_flow_fields_share/';
for planes = 1:length(x_planes)
        file_exp = sprintf('Phase_%g_x_%g.txt', phase_list(phase_search), x_planes(planes));
        exp = readmatrix(fullfile(folder_exp,file_exp));
        x_exp = exp(:,1);
        y_exp = exp(:,2);
        z_exp = exp(:,3);
        U_exp = exp(:,4);
        xr = reshape(x_exp,[801 801]);
        yr = reshape(y_exp,[801 801]);
        zr = reshape(z_exp,[801 801]);
        Uxr = reshape(U_exp,[801 801]);

        surf(xr/2,yr/2,zr/2,Uxr,'EdgeColor','none')
        hold on

        plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25) 
end
grid off
box on
txt = 'Exp';
text(0, 0, 1.25, txt, Rotation=-12);
xlabel('X/D [-]', interpreter = 'latex', FontSize=11)
label_h = ylabel('Y/D [-]', interpreter = 'latex', FontSize=11);
label_h.Position(1) = 0.52; % change horizontal position of ylabel
label_h.Position(2) = 0; % change vertical position of ylabel
label_h.Position(3) = -0.78;
zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
daspect([0.15 1 1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels([-0.27, 0.067, 0.27, 0.43])
clim([0.2, 1.1])
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);
shading interp

a = 11;
cmp = jet(a);
colormap(cmp)

if phase_search == 1
    cbar = colorbar('eastoutside');
    cbar.AxisLocation = 'out';
    colorbarpos=cbar.Position;
    %colorbarpos(3)=colorbarpos(3)*3.75;
    colorbarpos(1) = 0.9;
    colorbarpos(2) = 0.3;
    %colorbarpos(4)=colorbarpos(4)*0.3;
    ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
    set(cbar,'Position',colorbarpos);
    clim([0.2, 1.1])
end

set(ax1,'TickLabelInterpreter', 'latex', fontsize = 10)
set(ax2,'TickLabelInterpreter', 'latex', fontsize = 10)
% zlabel(tcl, 'Z/D [-]', interpreter = 'latex', FontSize=11)

exportgraphics(IsometricVelocityContourCoreSensitivity, sprintf(append(path_figures,'vel_contour_core_size_sensitivity_azimuth_%g_updated.pdf'),phase_list(phase_search)), 'Resolution', 600);
end


%% Isometric plots- vorticity contours
% Not in the paper (export commented out): omega_x*D/U_inf on the four PIV planes for every azimuth,
% five tiles: default / 75 % bound and trailing vortex core / LB dynamic stall (older run, folder
% data_CACTUS_discrete_dynamic_stall) / increased C_l and C_d / PIV.

for phase_search = 1:length(phase_list)

IsometricVorticityContour = figure('position', [50, 100, 600, 600]);
tcl = tiledlayout(5,1,'tilespacing','none', Padding='tight');

x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.0075,0.0075], [0.0075,0.0075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

%CACTUS - default
ax1 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    file = sprintf('data_CACTUS_discrete/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    % omega_x*D/U_inf [-] (the end-of-line comment is copied from the velocity section).
    norm_vort = cactus.vortx*D/U;  % Adding 1 to give us the streamwise velocity from induced velocity
    norm_vort(norm_vort<0.05 & norm_vort>-0.05) = nan;  % blank |omega_x*D/U_inf| < 0.05
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vort, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end

grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex')
clim([-7.5, 7.5])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS - default';
text(0.27, 0, 1.25, txt, Rotation=-15);

%CACTUS - 75% b and t vort
ax2 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    file = sprintf('data_CACTUS_discrete_75p_bound_trailing/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vort = cactus.vortx*D/U;  % Adding 1 to give us the streamwise velocity from induced velocity
    norm_vort(norm_vort<0.05 & norm_vort>-0.05) = nan;
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vort, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end

grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex')
clim([-7.5, 7.5])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS - 75% b and t vort';
text(0.27, 0, 1.25, txt, Rotation=-15);

%CACTUS - dynamic stall
ax3 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    file = sprintf('data_CACTUS_discrete_dynamic_stall/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vort = cactus.vortx*D/U;  % Adding 1 to give us the streamwise velocity from induced velocity
    norm_vort(norm_vort<0.05 & norm_vort>-0.05) = nan;
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vort, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end

grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex')
clim([-7.5, 7.5])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS - LB dynamic stall';
text(0.27, 0, 1.25, txt, Rotation=-15);

%CACTUS - cl cd
ax4 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    file = sprintf('data_CACTUS_discrete_cl_cd/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vort = cactus.vortx*D/U;  % Adding 1 to give us the streamwise velocity from induced velocity
    norm_vort(norm_vort<0.05 & norm_vort>-0.05) = nan;
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vort, x_planes(planes)/1000/D, [], [], "nearest");

    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end

grid off
box on
daspect([0.15 1 1])
zlabel('Z/D [-]', interpreter = 'latex')
clim([-7.5, 7.5])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS - increased Cl Cd';
text(0.27, 0, 1.25, txt, Rotation=-15);

%Experiment
ax5 = nexttile(tcl);
folder_exp = 'Experimental_data_DBensason/Stitched_flow_fields_share/';
for planes = 1:length(x_planes)
        file_exp = sprintf('Phase_%g_x_%g.txt', phase_list(phase_search), x_planes(planes));
        exp = readmatrix(fullfile(folder_exp,file_exp));
        x_exp = exp(:,1);
        y_exp = exp(:,2);
        z_exp = exp(:,3);
        U_exp = exp(:,4);
        % Column 7: streamwise vorticity; multiplied by U/chord below, i.e. stored as omega_x*c/U_inf.
        Vortx = exp(:,7);
        xr = reshape(x_exp,[801 801]);
        yr = reshape(y_exp,[801 801]);
        zr = reshape(z_exp,[801 801]);
        Uxr = reshape(U_exp,[801 801]);
        Vortxr = reshape(Vortx,[801 801])*U/chord;  % dimensional omega_x [1/s]

        surf(xr/2,yr/2,zr/2,Vortxr*D/U,'EdgeColor','none')
        hold on

        plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25) 
end

grid off
box on
txt = 'Exp';
text(0.27, 0, 1.25, txt, Rotation=-15);
xlabel('X/D [-]', interpreter = 'latex', FontSize=11)
label_h = ylabel('Y/D [-]', interpreter = 'latex', FontSize=11);
label_h.Position(1) = 0.52; % change horizontal position of ylabel
label_h.Position(2) = 0; % change vertical position of ylabel
label_h.Position(3) = -0.78;
zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
daspect([0.15 1 1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels([-0.27, 0.067, 0.27, 0.43])
clim([-7.5, 7.5])
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);
% shading interp

colormap(brewermap(51, '-RdBu'));

if phase_search == length(phase_list)
    cbar = colorbar('eastoutside');
    cbar.AxisLocation = 'out';
    colorbarpos=cbar.Position;
    colorbarpos(1) = 0.89;
    colorbarpos(2) = 0.275;
    cbar.Ticks = [-7.5:2.5:7.5];
    ylabel(cbar,'$\omega_x D/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
    set(cbar,'Position',colorbarpos);
    clim([-7.5, 7.5])
end

set(ax1,'TickLabelInterpreter', 'latex', fontsize = 10)
set(ax2,'TickLabelInterpreter', 'latex', fontsize = 10)

% exportgraphics(IsometricVorticityContour, sprintf(append(path_figures,'isometric_vort_contour_azimuth_%g.pdf'),phase_list(phase_search)), 'Resolution', 600);
end

%% Compare blade loads between the different models
% Blade-load comparison between the CACTUS variants (blade element output read with ReadCACTUSFile.m).

%% Read CACTUS file data for all cases
% Constants for the load post-processing.
rho = 1.225;  % air density [kg/m^3] used to dimensionalise CACTUS loads; cancels in F/(0.5*rho*U^2*A)
pitch = 0;  % pitch offset beta [deg]
Nel = 36;  % blade elements of blade 1 in the output (upper + lower)
azimuthal_resolution = 144;  % azimuthal steps per revolution of the default runs; halved (72) for the *_72_theta runs below
Area = 1.287;  % rotor frontal area A [m^2]
F_non_dim = (0.5*rho*U^2*Area);  % force normalisation 0.5*rho*U_inf^2*A [N]
F_non_dim_cener = (0.5*rho*12^2*12870);  % full-scale X-Rotor normalisation (U = 12 m/s, A = 12870 m^2) for the WES 2024 CENER data; not used below
cross_beam_length = 0.5;  % cross-beam length [m]

%% Load the cener data
% Full-scale X-Rotor results of the WES 2024 model comparison (CENER URANS 'cener_snappy' and QBlade structs).
% Only their azimuth/span vectors are used in the spanwise-distribution section below. Hard-coded absolute paths.
load("C:\Users\adhyanthgiriaj\OneDrive - Delft University of Technology\PhD Content\Publications\Journals\Comparison of aerodynamic models\data_structures\cener_snappy.mat");
load("C:\Users\adhyanthgiriaj\OneDrive - Delft University of Technology\PhD Content\Publications\Journals\Comparison of aerodynamic models\data_structures\qblade.mat");

%% Read CACTUS file for default case
% Default case: no dynamic stall, 144 azimuthal steps/rev (folder low_resolution_flowfield_fine_phases).
path_cactus_default = 'O:\CACTUS_data\low_resolution_flowfield_fine_phases\';
filenameCACTUS = append(path_cactus_default, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_default, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_default, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
% ReadCACTUSFile returns for blade 1 (rows = elements, lower blade assumed first, columns = azimuth of the last
% revolution): Azimuth [deg], AoA [deg], ZCoord [m], NormalForce F_n and TangentialForce F_t per unit span
% [N/m] (F_n positive away from the axis per the paper's Fig. A2/A3 captions), Ur = V_rel/U_inf, Span =
% distance from the blade root [m],
% Radius = local radius [m], El_Len = element length [m], Induction_U/V/W (normalised), CP, CT of the last
% revolution, Span_coordinate = signed span [m] (negative lower blade, positive upper blade).
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;  % true for upper-blade elements (Z > 0)
% VA: all-zero inclination placeholder, so cos(VA) = 1 in the thrust projection.
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;  % torque per unit span F_t*r [N]
% Streamwise projection of the sectional force as coded [N/m]: T' = -F_t*cos(theta) + F_n*cos(VA)*sin(theta),
% VA = 0. NOTE: the factor cos(cone angle) on F_n (coned blades) is omitted, and the sign of the F_n term
% depends on the F_n sign convention/azimuth origin (see plot_validation_paper_contours.m); the thrust is not
% plotted in this script.
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;  % normal-force moment about the blade root per unit span [N]

% Blade-integrated (sum over elements x element length) torque [N m], thrust, F_t and F_n [N] vs azimuth.
% The same post-processing is repeated for every case below.
cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_default').
cactus_default = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for 90% trailing vorticity
% Case with modified trailing vortex setting ('90% trailing vorticity', folder low_resolution_90_trailing_vortices;
% presumably the trailing-vortex core-radius factor, see the header).
path_cactus_90_t_vort = 'O:\CACTUS_data\low_resolution_90_trailing_vortices\';
filenameCACTUS = append(path_cactus_90_t_vort, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_90_t_vort, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_90_t_vort, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_90_t_vort').
cactus_90_t_vort = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with dynamic stall
% Case with LB dynamic stall (144 steps/rev).
path_cactus_ds = 'O:\CACTUS_data\low_resolution_dynamic_stall\';
filenameCACTUS = append(path_cactus_ds, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_ds, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_ds, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_dynamic_stall').
cactus_dynamic_stall = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization
% Case with bound and trailing vortex core at 75 % (folder low_resolution_75p_bound_trailing_vortices).
% NOTE: the section title above is copied from another block; this is the 75 % core case.
path_cactus_75_b_t = 'O:\CACTUS_data\low_resolution_75p_bound_trailing_vortices\';
filenameCACTUS = append(path_cactus_75_b_t, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_75_b_t, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_75_b_t, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_75_b_t').
cactus_75_b_t = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization
% Case with 72 azimuthal steps/rev, no dynamic stall (azimuthal_resolution/2 is passed to ReadCACTUSFile).
path_cactus_72_theta = 'O:\CACTUS_data\low_resolution_72_theta\';
filenameCACTUS = append(path_cactus_72_theta, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta').
cactus_72_theta = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization
% Case with 72 steps/rev and dynamic stall (labelled 'XFOIL Re = 150K Ncrit = 8' in a commented legend below).
path_cactus_72_theta_DS = 'O:\CACTUS_data\low_resolution_72_theta_DS\';
filenameCACTUS = append(path_cactus_72_theta_DS, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS').
cactus_72_theta_DS = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization - at lower Re
% Case with 72 steps/rev, dynamic stall, XFOIL polars at Re = 80k (Ncrit 8 per a commented legend).
path_cactus_72_theta_DS_80k = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_Re\';
filenameCACTUS = append(path_cactus_72_theta_DS_80k, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS_80k, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS_80k, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS_80k').
cactus_72_theta_DS_80k = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization - Sheldahl
% Case with 72 steps/rev, dynamic stall, Sheldahl & Klimas polars at Re = 80k.
path_cactus_72_theta_DS_80_SK = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_SK\';
filenameCACTUS = append(path_cactus_72_theta_DS_80_SK, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS_80_SK, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS_80_SK, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS_80k_SK').
cactus_72_theta_DS_80k_SK = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization - Sheldahl
% Case with 72 steps/rev, dynamic stall, XFOIL Re = 80k, Ncrit = 7.
% NOTE: section titles 'Sheldahl' from here on are copied; see the folder name.
path_cactus_72_theta_DS_80_N7 = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N7\';
filenameCACTUS = append(path_cactus_72_theta_DS_80_N7, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS_80_N7, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS_80_N7, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS_80k_N7').
cactus_72_theta_DS_80k_N7 = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization - Sheldahl
% FINAL SETUP used in the paper: 72 steps/rev, dynamic stall, XFOIL Re = 80k, Ncrit = 4, vortex core 100 %.
path_cactus_72_theta_DS_80_N4 = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N4\';
filenameCACTUS = append(path_cactus_72_theta_DS_80_N4, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS_80_N4, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS_80_N4, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS_80k_N4').
cactus_72_theta_DS_80k_N4 = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization - Sheldahl
% Final setup with the bound/trailing vortex core reduced to 75 %.
path_cactus_72_theta_DS_80_N4_75p = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N4_75p\';
filenameCACTUS = append(path_cactus_72_theta_DS_80_N4_75p, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS_80_N4_75p, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS_80_N4_75p, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS_80k_N4_75p').
cactus_72_theta_DS_80k_N4_75p = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization - Sheldahl
% Final setup with the bound/trailing vortex core reduced to 50 % (Fig. A2/A3).
path_cactus_72_theta_DS_80_N4_50p = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N4_50p\';
filenameCACTUS = append(path_cactus_72_theta_DS_80_N4_50p, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS_80_N4_50p, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS_80_N4_50p, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS_80k_N4_50p').
cactus_72_theta_DS_80k_N4_50p = cactus; %Stores the values for the default 

clear cactus;

%% Read CACTUS file for case with larger azimuthal discretization - Sheldahl
% Final setup with the bound/trailing vortex core reduced to 25 %.
path_cactus_72_theta_DS_80_N4_25p = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N4_25p\';
filenameCACTUS = append(path_cactus_72_theta_DS_80_N4_25p, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS_80_N4_25p, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS_80_N4_25p, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS_80k_N4_25p').
cactus_72_theta_DS_80k_N4_25p = cactus; %Stores the values for the default 

clear cactus;


%% Read CACTUS file for case with larger azimuthal discretization - Sheldahl
% Final setup with the bound/trailing vortex core reduced to 10 % (Fig. A2/A3/A4).
path_cactus_72_theta_DS_80_N4_10p = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N4_10p\';
filenameCACTUS = append(path_cactus_72_theta_DS_80_N4_10p, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS_80_N4_10p, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS_80_N4_10p, 'ScaledXRot_Pitch0.000000.geom');

% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution/2, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;

cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Store this case under its own name ('cactus_72_theta_DS_80k_N4_10p').
cactus_72_theta_DS_80k_N4_10p = cactus; %Stores the values for the default 

clear cactus;


%% Plot to compare the blade forces between default, reduced vortex core size, and DS model 
% Fig. A2 of WES 2025: blade-integrated normal force (solid) and tangential force (dashed) of blade 1
% (upper + lower halves) vs azimuth, normalised by 0.5*rho*U_inf^2*A, for vortex core size 100 % (final setup),
% 50 % and 10 %. Other cases are kept as commented lines.
% NOTE: the tangential force of the 10 % case is drawn with '-' (solid) instead of '--'.

%Plotting 
Norm_Tang_integrated_Fig = figure('position',[50,50,600,250],'renderer','Painters');

% plot(cactus_default.Azimuth(1,:),cactus_default.NormalForce_integrated/F_non_dim,'linewidth',1,'displayname','CACTUS - default','color',colour.black)
hold on
% plot(cactus_75_b_t.Azimuth(1,:),cactus_75_b_t.NormalForce_integrated/F_non_dim,'linewidth',1,'displayname','CACTUS - 75% vort','color',colour.red)
% plot(cactus_72_theta_DS.Azimuth(1,:), cactus_72_theta_DS.NormalForce_integrated/F_non_dim,'linewidth',1.5,'displayname','XFOIL Re = 150K Ncrit = 8','color',colour.pastel_blue)
% plot(cactus_72_theta_DS_80k.Azimuth(1,:), cactus_72_theta_DS_80k.NormalForce_integrated/F_non_dim,'linewidth',1,'displayname','XFOIL Re = 80K Ncrit = 8','color',colour.pastel_light_green)
% plot(cactus_72_theta_DS_80k_SK.Azimuth(1,:), cactus_72_theta_DS_80k_SK.NormalForce_integrated/F_non_dim, '-', 'linewidth',1,'displayname','S&K Re = 80K','color',colour.red)
plot(cactus_72_theta_DS_80k_N4_10p.Azimuth(1,:), cactus_72_theta_DS_80k_N4_10p.NormalForce_integrated/F_non_dim, '-', 'linewidth',1,'displayname','XFOIL Re = 80K Ncrit = 4 - 10%','color',colour.pastel_blue)
plot(cactus_72_theta_DS_80k_N4_50p.Azimuth(1,:), cactus_72_theta_DS_80k_N4_50p.NormalForce_integrated/F_non_dim, '-', 'linewidth',1,'displayname','XFOIL Re = 80K Ncrit = 4 - 50%','color',tud.grey)
plot(cactus_72_theta_DS_80k_N4.Azimuth(1,:), cactus_72_theta_DS_80k_N4.NormalForce_integrated/F_non_dim, '-', 'linewidth',1,'displayname','XFOIL Re = 80K Ncrit = 4','color',colour.red)
legend('location','best','numcolumns',1, 'AutoUpdate','off')  % freeze the legend so the tangential-force lines are not added to it

% plot(cactus_default.Azimuth(1,:),cactus_default.TangentialForce_integrated/F_non_dim,'--', 'linewidth',1,'displayname','CACTUS - default','color',colour.black)
hold on
% plot(cactus_75_b_t.Azimuth(1,:),cactus_75_b_t.TangentialForce_integrated/F_non_dim,'--', 'linewidth',1,'displayname','CACTUS - 75% vort','color',colour.red)
% plot(cactus_72_theta_DS.Azimuth(1,:), cactus_72_theta_DS.TangentialForce_integrated/F_non_dim, '--','linewidth',1.5,'displayname','XFOIL Re = 150K Ncrit = 8','color',colour.pastel_blue)
plot(cactus_72_theta_DS_80k_N4_50p.Azimuth(1,:), cactus_72_theta_DS_80k_N4_50p.TangentialForce_integrated/F_non_dim, '--', 'linewidth',1,'displayname','XFOIL Re = 80K Ncrit = 4 - 50%','color',tud.grey)
% plot(cactus_72_theta_DS_80k_SK.Azimuth(1,:), cactus_72_theta_DS_80k_SK.TangentialForce_integrated/F_non_dim, '--', 'linewidth',1,'displayname','S&K Re = 80K','color',colour.red)
plot(cactus_72_theta_DS_80k_N4_10p.Azimuth(1,:), cactus_72_theta_DS_80k_N4_10p.TangentialForce_integrated/F_non_dim, '-', 'linewidth',1,'displayname','XFOIL Re = 80K Ncrit = 4 - 10%','color',colour.pastel_blue)
plot(cactus_72_theta_DS_80k_N4.Azimuth(1,:), cactus_72_theta_DS_80k_N4.TangentialForce_integrated/F_non_dim, '--', 'linewidth',1,'displayname','XFOIL Re = 80K Ncrit = 4','color',colour.red)
xlabel('Azimuth \theta [deg]')
ylabel('$\frac{F}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
xlim([0,360])
ylim([-1, 1.25])
xticks([0:90:360])
yticks([-1:0.25:1.25]);
grid on

exportgraphics(Norm_Tang_integrated_Fig, sprintf(append(path_figures,'integrated_forces_sensitivity_updated.eps')));
% exportgraphics(Norm_Tang_integrated_Fig, sprintf(append(path_figures,'review_sensitivity_to_polars.eps')));

%% Contour plot to show the spanwise distribution of normal loads
% Fig. A3 of WES 2025: spanwise normal force F_n/(0.5*rho*U_inf^2*A) [1/m] vs azimuth and normalised span
% (signed span / max upper span; negative = lower blade) for core size 100 % / 50 % / 10 %.

azimuth = cactus_default.Azimuth(1,:);  % azimuth of the default (144-step) run [deg]
% Unused helper array.
zero_line = zeros(length(azimuth));
span = cactus_default.Span_coordinate/max(cactus_default.Span_coordinate);  % normalised signed span of the default run (only its minimum is used, for the y limits)

[azimuth, span] = meshgrid(azimuth,span);

% Azimuth / normalised span grid of a 72-step run; used as the plotting grid for all 72-step cases below.
%Accounting for the different azimuthal resolution
azimuth_72 = cactus_72_theta.Azimuth(1,:);
span_72 = cactus_72_theta.Span_coordinate/max(cactus_72_theta.Span_coordinate);

[azimuth_72, span_72] = meshgrid(azimuth_72,span_72);


% Grids for the full-scale CENER and QBlade data of WES 2024 (prepared but not plotted here).
% qblade(2,5) selects one operating case of that struct array (index meaning not documented here).
% Now accounting for the cener data
azimuth_cener = cener_snappy.Azimuth(1,:);
span_upper = linspace(0,1, 11);
span_lower = linspace(min(cactus_default.Span_coordinate)/max(cactus_default.Span_coordinate), 0, 11);

[azimuth_cener_upper, span_cener_upper] = meshgrid(azimuth_cener, span_upper);
[azimuth_cener_lower, span_cener_lower] = meshgrid(azimuth_cener, span_lower);

% %Comparing with full-scale CACTUS results
% azimuth_full = cactus(2,5).Azimuth(1,:);
% span_full = cactus(2,5).Span_coordinate/max(cactus(2,5).Span_coordinate);

%Comparing with Qblade data
azimuth_qb = qblade(2,5).Azimuth;
span_qb_lower = -qblade(2,5).Span(1:13);
span_qb_upper = qblade(2,5).Span(14:end);

span_qb = [span_qb_lower, span_qb_upper]/max(qblade(2,5).Span);

[azimuth_qb, span_qb] = meshgrid(azimuth_qb, span_qb);


%Plotting 
Norm_Tang_distribution_Fig = figure('position', [100, 100, 1400, 400], 'renderer','Painters');
tcl = tiledlayout(1, 3, TileSpacing='tight', Padding='compact');

ax1 = nexttile(tcl);

force = cactus_72_theta_DS_80k_N4.NormalForce;  % final setup (core 100 %), F_n per unit span [N/m]
h = surf(azimuth_72, span_72, force/F_non_dim, 'edgealpha', 0);
xlim([0,360])
ylim([min(span(:,1)),1])
hold on
shading interp
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 11)
title('XFOIL Re = 80K Ncrit = 4', Interpreter='latex')
xticks([0:90:360])
yticks([-0.6:0.2:1])
caxis([-1, 1])
view(2)
ylabel('Span [-]')
xlabel('Azimuth \theta [deg]')
shading interp

ax2 = nexttile(tcl);
%First plot upper blade
% core 50 %
force = cactus_72_theta_DS_80k_N4_50p.NormalForce;   %10.05 is the element length
h = surf(azimuth_72, span_72, force/F_non_dim, 'edgealpha', 0);
xlim([0,360])
ylim([min(span(:,1)),1])
shading interp
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 11)
title('XFOIL Re = 80K Ncrit = 4 $50\%$', Interpreter='latex')
xticks([0:90:360])
yticks([-0.6:0.2:1])
yticklabels([])
caxis([-1, 1])
view(2)
xlabel('Azimuth \theta [deg]')
shading interp


ax3 = nexttile(tcl);
%First plot upper blade
% core 10 %
force = cactus_72_theta_DS_80k_N4_10p.NormalForce;   %10.05 is the element length
h = surf(azimuth_72, span_72, force/F_non_dim, 'edgealpha', 0);
xlim([0,360])
ylim([min(span(:,1)),1])
shading interp
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 11)
title('XFOIL Re = 80K Ncrit = 4 $10\%$', Interpreter='latex')
xticks([0:90:360])
yticks([-0.6:0.2:1])
yticklabels([])
caxis([-1, 1])
view(2)
xlabel('Azimuth \theta [deg]')
shading interp

xlabel('Azimuth \theta [deg]')
xticks([0:90:360])
yticks([-0.6:0.2:1])
grid on

colormap(brewermap(51,'-RdBu'))
cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(3)=colorbarpos(3)*3.75;
colorbarpos(1) = 0.95;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Normal Force [-]', 'interpreter', 'latex', 'FontSize', 16)
set(cbar,'Position',colorbarpos);
caxis([-1, 1])

exportgraphics(Norm_Tang_distribution_Fig, sprintf(append(path_figures,'spanwise_distribution_sensitivity_updated.pdf')), 'Resolution', 600);
% exportgraphics(Norm_Tang_distribution_Fig, sprintf(append(path_figures,'review_sensitivity_to_polars_spanwise.pdf')), 'Resolution', 600);
