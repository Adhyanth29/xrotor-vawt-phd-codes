% plot_validation_paper_contours.m
%
% Main plotting script for the NON-PITCHED (beta = 0 deg) results of
%   A. Giri Ajay, D. Bensason, D. De Tavernier, "Validation of the near wake of a scaled X-Rotor
%   vertical-axis wind turbine predicted by a free-wake vortex model", Wind Energ. Sci. 10, 1829-1847 (2025),
%   doi:10.5194/wes-10-1829-2025.
% Compares the CACTUS free-wake vortex model (lifting lines, LB dynamic stall, 72 azimuthal steps per revolution,
% XFOIL polars Re = 8.1e4, Ncrit = 4) with phase-locked stereo-PIV of the 1:100 scaled X-Rotor (D = 1.5 m at the
% tips, NACA0021, c = 0.075 m, lambda = 4, U_inf = 4 m/s) measured by D. Bensason in the TU Delft Open Jet Facility.
%
% Sections and the paper figures they produce (PDFs written to figures_publication/):
%   * Isometric u/U_inf contours, CACTUS (top tile) vs PIV (bottom tile), planes X/D = -0.27, 0.067, 0.27, 0.43,
%     one PDF per azimuth theta = 0, 45, 90, 135 deg  -> Fig. 6  (isometric_vel_contour_azimuth_<theta>_updated.pdf)
%   * Isometric omega_x*D/U_inf contours + CACTUS isosurfaces at +-6, same planes/azimuths
%     -> Fig. 7  (isometric_vort_contour_azimuth_<theta>_updated.pdf)
%   * Phase-averaging of the CACTUS volume over theta = 0:5:175 deg (one blade passage of the 2-bladed rotor),
%     saved to data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/cactus_averaged_pitch_0.mat
%   * Time-averaged vertical velocity w/U_inf on horizontal planes Z/D = 0.29, 0.1, -0.05, -0.14 (top view)
%     -> Fig. 13 (vertical_velocity_time_averaged_updated.pdf)
%   * Exploratory (not exported): w/U_inf on X-Z and Y-Z planes, time-averaged vorticity isosurfaces, Q-criterion.
%   * Spanwise normal force and angle of attack of blade 1 vs azimuth and height + blade-integrated F_n, F_t
%     -> Fig. 12 (forces_integrated_variation_updated.pdf)
%   * Exploratory: dF_n/dtheta, alpha contour (alpha_variation.pdf), digitised circulation curve, C_L from polar
%     lookup and d(C_L*c*V_rel)/dtheta.
%
% Coordinates: origin at the centre of the cross-beam (blade roots), X streamwise (positive downstream),
% Y lateral (Y > 0 windward half, where the PIV was measured), Z vertical (up). Lengths are normalised by D.
% Velocities are normalised by U_inf; vorticity by U_inf/D. Azimuth theta in deg, rotation anti-clockwise.
%
% Inputs (relative to the working folder unless noted):
%   colour.mat, tud.mat                       - colour structs 'colour' and 'tud' (RGB triplets) used for plotting
%   data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_<theta>_pitch_<beta>.mat
%       - struct CACTUS_3D with meshgrid arrays x, y, z [m] and the CACTUS INDUCED velocity U, V, W [m/s]
%         (u_total = U_inf + U) and vorticity vortx, vorty, vortz [1/s] (curl of the induced field, which equals
%         the curl of the total field since U_inf is uniform); written by convert_CACTUS_csv_mat.m via
%         create_CACTUS_field_data_structures.m (101^3 points, 9th revolution).
%   Experimental_data_DBensason/Stitched_flow_fields_share/Phase_<theta>_x_<x in mm>.txt
%       - stitched PIV planes, 801 x 801 points; columns used: 1-3 x, y, z, 4 u/U_inf, 7 streamwise vorticity
%         (see comments at the read-in below for the normalisation inferred from the code).
%   D:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N4\  - HARD-CODED ABSOLUTE PATH to the CACTUS blade-element
%       output (*_ElementData.csv, *_RevData.csv, *.geom) of the final setup, read with ReadCACTUSFile.m.
%   polars/NACA_0021_single_15e5.dat          - airfoil polar (alpha, C_l, C_d) used in the C_L post-processing section.
% Dependencies: create_XROTOR_3D.m, circle.m, circular_arrow.m (not in this folder), brewermap.m (File Exchange),
%   computeQCriterion.m, ReadCACTUSFile.m, interpolate_Cl_Cd.m.
% Run section by section (%% cells) from the folder that contains the data folders above. The figures depend on
% variables created in earlier sections (e.g. cactus_averaged, cactus_72_theta_DS).
%% Script to do all the necessary plotting required for this validation paper

clear all

%% Load the colour stuff
% Colour palettes (structs of RGB triplets) used throughout.

load colour.mat
load tud.mat

%% Load constants
% Operating point and simulation constants of the scaled X-Rotor (WES 2025, Table 1).
D = 1.5;  % rotor diameter at the blade tips [m]
U = 4;  % freestream velocity U_inf [m/s]
chord = 0.075;  % blade chord c [m] (constant, NACA0021)
time_step = 72;  % CACTUS time steps per revolution (only used when the field files are created)
phase_list = 0:45:135;  % phase-locked azimuths theta of the PIV measurements [deg]
pitch_list = -10:10:10;  % fixed blade pitch offsets beta of the upper blades [deg]
tsr = 4;  % tip-speed ratio lambda = omega*R/U_inf at the blade tips [-]
rev = 9; %We are taking the values from the 9th revolution. 

%% Loading the planes conducted in the experiments
% Streamwise positions of the measured PIV planes. x_planes/1000/D gives X/D = -0.267, 0.067, 0.267, 0.433
% (rounded to -0.27, 0.067, 0.27, 0.43 in the paper).
x_planes = [-400, 100, 400, 650];    % This is in mm (which should be converted as and when required)
% lateral slice positions y/R (not used in the active sections of this script)
yslice_list = -2:0.25:2;  %As a function of R

%% Path for figures
path_figures = 'figures_publication/';  % output folder for the publication figures

%% Currently only analysing pitch 0
% Index of the beta = 0 deg case in pitch_list; all sections of this script use the non-pitched case.
pitch_search  = find(pitch_list == 0);

%% Create the geometry render of the X-Rotor
% Tower dimensions for the 3-D rendering of the rotor with create_XROTOR_3D [m].
tower_height = 1.5;
tower_diameter = 0.05;

%% Isometric plots- velocity contours
% Fig. 6 of WES 2025: normalised streamwise velocity u/U_inf on the planes X/D = -0.27, 0.067, 0.27, 0.43,
% CACTUS (top tile) vs stereo-PIV (bottom tile); one figure/PDF per azimuth theta = 0, 45, 90, 135 deg.
% Isometric view; the X axis is stretched (daspect 0.15) so the planes are visible.

for phase_search = 1:length(phase_list)

IsometricVelocityContour = figure('position', [50, 100, 600, 400], 'renderer','OpenGL');
tcl = tiledlayout(2,1,'tilespacing','none', Padding='tight');

% 3-D rotor geometry at this azimuth (struct with tower/strut/blade surfaces). Not drawn in this section.
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.0075,0.0075], [0.0075,0.0075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

% --- Top tile: CACTUS ---
%CACTUS
ax1 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    % CACTUS volume at this azimuth for beta = 0 (final setup: LB dynamic stall, 72 steps/rev).
    % NOTE: the same file is re-loaded for every plane; it does not depend on the plane index.
    file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    norm_vel = cactus.U/U+1;  % Adding 1 to give us the streamwise velocity from induced velocity
    s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vel, x_planes(planes)/1000/D, [], [], "nearest");  % colour slice of u/U_inf at X = x_plane (nearest grid point)

    hold on
    % Isometric camera direction (azimuth/elevation from the view vector).
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    hold on
    s_x.EdgeAlpha = 0;
    
    
    % Dashed outline of the rotor's projected frontal area on the plane X = const (in units of D):
    % Y/D from the root radius 0.25 m (= 1/6 D) to the tip radius 0.75 m (= 0.5 D);
    % Z/D = 1 m*cos(30 deg)/1.5 at the upper tips and -0.65 m*cos(50 deg)/1.5 at the lower tips,
    % with the blade roots at Z = 0 (cross-beam). Same outline is reused in every plane plot below.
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
clim([0.2, 1.1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS';
text(0.27, 0, 1.25, txt, Rotation=-15);


% --- Bottom tile: stereo-PIV (Bensason et al. 2023 data set, beta = 0) ---
%Experiment
ax2 = nexttile(tcl);
folder_exp = 'Experimental_data_DBensason/Stitched_flow_fields_share/';
for planes = 1:length(x_planes)
        % Stitched PIV plane at this azimuth and x position (x in mm in the file name).
        file_exp = sprintf('Phase_%g_x_%g.txt', phase_list(phase_search), x_planes(planes));
        exp = readmatrix(fullfile(folder_exp,file_exp));
        x_exp = exp(:,1);  % column 1: x coordinate (plotted as x/2 on X/D axes, i.e. the file appears to store x/R)
        y_exp = exp(:,2);  % column 2: y coordinate (same normalisation as x)
        z_exp = exp(:,3);  % column 3: z coordinate (same normalisation as x)
        U_exp = exp(:,4);  % column 4: streamwise velocity, plotted directly against the u/U_inf colour scale
        % Reshape the column data to the 801 x 801 stitched PIV grid.
        xr = reshape(x_exp,[801 801]);
        yr = reshape(y_exp,[801 801]);
        zr = reshape(z_exp,[801 801]);
        Uxr = reshape(U_exp,[801 801]);

        surf(xr/2,yr/2,zr/2,Uxr,'EdgeColor','none')  % divide coordinates by 2 to convert from units of R to units of D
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
clim([0.2, 1.1])
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);
% shading interp

% 11-level discrete jet colormap for u/U_inf in [0.2, 1.1].
a = 11;
cmp = jet(a);
colormap(cmp)

% Colour bar only on the last azimuth (figures are assembled side by side in the paper).
if phase_search == length(phase_list)
    cbar = colorbar('eastoutside');
    cbar.AxisLocation = 'out';
    colorbarpos=cbar.Position;
    %colorbarpos(3)=colorbarpos(3)*3.75;
    colorbarpos(1) = 0.9;
    colorbarpos(2) = 0.275;
    %colorbarpos(4)=colorbarpos(4)*0.3;
    ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
    set(cbar,'Position',colorbarpos);
    clim([0.2, 1.1])
end

set(ax1,'TickLabelInterpreter', 'latex', fontsize = 9)
set(ax2,'TickLabelInterpreter', 'latex', fontsize = 9)

exportgraphics(IsometricVelocityContour, sprintf(append(path_figures,'isometric_vel_contour_azimuth_%g_updated.pdf'),phase_list(phase_search)), 'Resolution', 600);
end


%% Isometric plots- vorticity contours
% Fig. 7 of WES 2025: normalised streamwise vorticity omega_x*D/U_inf on the same planes and azimuths,
% CACTUS (top, with semi-transparent isosurfaces omega_x*D/U_inf = +6 (red) and -6 (blue)) vs PIV (bottom).
% Colour range [-10, 10]; |omega_x*D/U_inf| < 0.05 is blanked ("very low values of vorticity are hidden").

for phase_search = 1:length(phase_list)

IsometricVorticityContour = figure('position', [50, 100, 550, 400]);
tcl = tiledlayout(2,1,'tilespacing','none', Padding='tight');

x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.0075,0.0075], [0.0075,0.0075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

%CACTUS
ax1 = nexttile(tcl);
hold on               

for planes = 1:length(x_planes)
    file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus = CACTUS_3D;
    clear CACTUS_3D
    % Normalised CACTUS streamwise vorticity omega_x*D/U_inf [-].
    % NOTE: the end-of-line comment on the next line is copied from the velocity section; no +1 is added here.
    norm_vort = cactus.vortx*D/U;  % Adding 1 to give us the streamwise velocity from induced velocity
    norm_vort(norm_vort<0.05 & norm_vort>-0.05) = nan;  % blank near-zero vorticity so it is not coloured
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

%Obtaining the isocontours here - overlapped with the planes
%Get the isosurfaces of the vorticity in x
% Isosurfaces of omega_x*D/U_inf = +6 and -6 of the whole CACTUS volume (last loaded azimuth, i.e. the current
% one), overlaid on the CACTUS tile to show the 3-D path of the trailing/tip vortices.
Vortx_iso_positive = isosurface(cactus.x/D, cactus.y/D, cactus.z/D, cactus.vortx*D/U, 6);
Vortx_iso_negative = isosurface(cactus.x/D, cactus.y/D, cactus.z/D, cactus.vortx*D/U, -6);   

%Patching the isosurfaces
p = patch(Vortx_iso_positive);
set(p,'FaceColor',tud.red);  %Red
set(p,'FaceAlpha',0.10);
set(p,'EdgeColor','none');
hold on

%Patching the isosurfaces
p = patch(Vortx_iso_negative);
set(p,'FaceColor',tud.blue);  %Red
set(p,'FaceAlpha',0.10);
set(p,'EdgeColor','none');
hold on

grid off
box on
daspect([0.25 1 1])
zlabel('Z/D [-]', interpreter = 'latex')
clim([-10, 10])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels("")
yticklabels("")
txt = 'CACTUS';
text(0.27, 0, 1.25, txt, Rotation=-15);


%Experiment
ax2 = nexttile(tcl);
folder_exp = 'Experimental_data_DBensason/Stitched_flow_fields_share/';
for planes = 1:length(x_planes)
        file_exp = sprintf('Phase_%g_x_%g.txt', phase_list(phase_search), x_planes(planes));
        exp = readmatrix(fullfile(folder_exp,file_exp));
        x_exp = exp(:,1);
        y_exp = exp(:,2);
        z_exp = exp(:,3);
        U_exp = exp(:,4);
        % column 7: streamwise vorticity. The code multiplies it by U/chord and then by D/U, i.e. it treats the file
        % value as omega_x*c/U_inf (inferred from this scaling only; the file format itself is not documented here).
        Vortx = exp(:,7);
        xr = reshape(x_exp,[801 801]);
        yr = reshape(y_exp,[801 801]);
        zr = reshape(z_exp,[801 801]);
        Uxr = reshape(U_exp,[801 801]);
        Vortxr = reshape(Vortx,[801 801])*U/chord;  % omega_x [1/s] if column 7 is omega_x*c/U_inf (see above)

        surf(xr/2,yr/2,zr/2,Vortxr*D/U,'EdgeColor','none')  % plotted as omega_x*D/U_inf
        hold on

        plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25) 
end

% %Patching the isosurfaces
% p = patch(Vortx_iso_positive);
% set(p,'FaceColor',tud.red);  %Red
% set(p,'FaceAlpha',0.10);
% set(p,'EdgeColor','none');
% hold on
% 
% %Patching the isosurfaces
% p = patch(Vortx_iso_negative);
% set(p,'FaceColor',tud.blue);  %Red
% set(p,'FaceAlpha',0.10);
% set(p,'EdgeColor','none');
% hold on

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
daspect([0.25 1 1])
xlim([-0.3,0.5])
ylim([-0.75,0.75])
zlim([-0.5,0.75])
xticks([-0.27, 0.067, 0.27, 0.43])
yticks([-1:0.5:1])
zticks([-1:0.5:1])
xticklabels([-0.27, 0.067, 0.27, 0.43])
clim([-10, 10])
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);
% shading interp

% Diverging red-blue colormap (21 levels), red = positive omega_x.
colormap(brewermap(21, '-RdBu'));

if phase_search == length(phase_list)
    cbar = colorbar('eastoutside');
    cbar.AxisLocation = 'out';
    colorbarpos=cbar.Position;
    colorbarpos(1) = 0.85;
    colorbarpos(2) = 0.275;
    cbar.Ticks = [-10:2.5:10];
    ylabel(cbar,'$\omega_x D/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
    set(cbar,'Position',colorbarpos);
    clim([-10, 10])
end

set(ax1,'TickLabelInterpreter', 'latex', fontsize = 9)
set(ax2,'TickLabelInterpreter', 'latex', fontsize = 9)

exportgraphics(IsometricVorticityContour, sprintf(append(path_figures,'isometric_vort_contour_azimuth_%g_updated.pdf'),phase_list(phase_search)), 'Resolution', 600);
end


% Disabled block (kept for reference): attempted vortex identification/tracking on CACTUS planes with
% IDvortex (Graftieaux-type criterion, see MatLabSettings.m) using sub-domains listed in Vortex_tracking.xlsx.
% Not used in the paper.
% %% Vortex tracking - to then get location and circulation of the vortices
% 
% %NOTE: This does not work for some planes as the vortices are too close to
% %each other, thereby limiting the field size that we can provide. This
% %limits the POD to detect the vortices.
% 
% %The vortex tracking algorithm takes in spatial parameters in (mm) and the
% %velocities in m/s
% 
% for sheet = 1:4
% 
%     % Read in the values from the excel_sheet to send a subset of the
%     % vortices
% 
%     filename = 'Vortex_tracking.xlsx';
%     vortex_tracking = readmatrix(filename, Sheet=sheet);
%     x_track_RAW = vortex_tracking(:,1);
%     azimuth_track_RAW = vortex_tracking(:,2);
%     y_min_track_RAW = vortex_tracking(:,3);
%     y_max_track_RAW = vortex_tracking(:,4);
%     z_min_track_RAW = vortex_tracking(:,5);
%     z_max_track_RAW = vortex_tracking(:,6);
% 
%     for i = 1:length(x_track_RAW)
% 
%         %get the tracked values corresponding to 'i'
%         x_track = x_track_RAW(i);  %This value is written dimensionally
%         azimuth_track = azimuth_track_RAW(i);
%         y_min_track = y_min_track_RAW(i);
%         y_max_track = y_max_track_RAW(i);
%         z_min_track = z_min_track_RAW(i);
%         z_max_track = z_max_track_RAW(i);
% 
%         planes = find(x_planes == x_track);
%         phase_search = find(phase_list == azimuth_track);
%         x_track = x_track/1000/D;
% 
%         file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
%             load(file);
%             cactus = CACTUS_3D;
%             clear CACTUS_3D
%             norm_vel = cactus.U/U+1;  % Adding 1 to give us the streamwise velocity from induced velocity
%             %invisible figure
%             fig = figure('Visible','off');
%             hold on
%             s_y = slice(cactus.x/D, cactus.y/D, cactus.z/D, cactus.V/U, x_planes(planes)/1000/D, [], [], "nearest");
%             s_z = slice(cactus.x/D, cactus.y/D, cactus.z/D, cactus.W/U, x_planes(planes)/1000/D, [], [], "nearest");
% 
%             %Extract the information from this slice.
%             x_extracted = get(s_y, 'XData');
%             y_extracted = get(s_y, 'YData');
%             z_extracted = get(s_y, 'ZData');
%             v_extracted = get(s_y, 'CData');
%             w_extracted = get(s_z, 'CData');
% 
% 
%             %Make a subset of the domain to isolate the vortex (or mask the values
%             %to be NaN if they are outside of the subset range
%             v_input = v_extracted;
%             v_input(y_extracted < y_min_track | y_extracted > y_max_track) = nan;
%             v_input(z_extracted < z_min_track | z_extracted > z_max_track) = nan;
% 
%             w_input = w_extracted;
%             w_input(y_extracted < y_min_track | y_extracted > y_max_track) = nan;
%             w_input(z_extracted < z_min_track | z_extracted > z_max_track) = nan;
% 
%             % Dimensionalise the variables to meet the vortex tracking algorithm
%             y_input = y_extracted*D*1000;
%             z_input = z_extracted*D*1000;
%             v_input = v_input*U;
%             w_input = w_input*U;
% 
%             %Make the coordinates single array
%             y_input = y_input(:,1);
%             z_input = z_input(1,:);
% 
%             %Perform the vortex tracking algorithm
%             UW_top_vortex = IDvortex(y_input, z_input, v_input', w_input');
% 
%             %Non-dimensionalising the values
%             UW_top_vortex(:, 1) = UW_top_vortex(:,1)/1000/D;
%             UW_top_vortex(:, 2) = UW_top_vortex(:,2)/1000/D;
%             UW_top_vortex(:, 3) = UW_top_vortex(:,3)/1000/1000/D/D;  %non-dimensionalising by (D^2)
%             UW_top_vortex(:, 4) = UW_top_vortex(:,4)/1000/1000/D/U;  %non-dimensionalising by (D*U)
% 
%             startRow = 2;  % Starting row (e.g., G2)
%             startCol = 'G';  % Starting column
% 
%             % Calculate the range for the current row
%             range = sprintf('%s%d', startCol, startRow + i - 1);
% 
%             % Write the current row of newData to the specified range
%             writematrix(UW_top_vortex, filename, 'Sheet', sheet, 'Range', range);
% 
%     end
% end

%% Time-averaging the results to discuss the flowfield inside the volume of the rotor
% Phase (time) average of the CACTUS volume for beta = 0 over theta = 0:5:175 deg (36 snapshots).
% The 2-bladed rotor is 180-deg periodic, so this half revolution represents the full-cycle mean.
% The result 'cactus_averaged' (same fields as CACTUS_3D: x, y, z [m]; induced U, V, W [m/s];
% vortx, vorty, vortz [1/s]) is used by the Fig. 13 and isosurface/Q-criterion sections below.

phase_list = 0:5:175;  % azimuths at which CACTUS volumes were saved [deg]

%Load the 0 azimuth case, and assign it to 'cactus_averaged'
phase_search = 1;
file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
load(file);
cactus_averaged = CACTUS_3D;
clear CACTUS_3D;

% Accumulate the remaining phases (sum, divided by the number of phases below).
%iteratively add the other phases velocity and vorticity to 'cactus'
for phase_search = 2:length(phase_list)

    file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    cactus1 = CACTUS_3D;
    clear CACTUS_3D;
     
    cactus_averaged.U = cactus_averaged.U + cactus1.U;
    cactus_averaged.V = cactus_averaged.V + cactus1.V;
    cactus_averaged.W = cactus_averaged.W + cactus1.W;
    cactus_averaged.vortx = cactus_averaged.vortx + cactus1.vortx;
    cactus_averaged.vorty = cactus_averaged.vorty + cactus1.vorty;
    cactus_averaged.vortz = cactus_averaged.vortz + cactus1.vortz;
end

%Do the averaging for the flow components
cactus_averaged.U = cactus_averaged.U/length(phase_list);
cactus_averaged.V = cactus_averaged.V/length(phase_list);
cactus_averaged.W = cactus_averaged.W/length(phase_list);
cactus_averaged.vortx = cactus_averaged.vortx/length(phase_list);
cactus_averaged.vorty = cactus_averaged.vorty/length(phase_list);
cactus_averaged.vortz = cactus_averaged.vortz/length(phase_list);

clear cactus1
% Cache the phase-averaged field so the following sections can be rerun without re-averaging.
save(sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/cactus_averaged_pitch_%g.mat', pitch_list(pitch_search)), 'cactus_averaged', '-v7.3');

% 
% %% Load 0 phase
% phase_search = 1;
% file = sprintf('data_CACTUS_discrete/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
% load(file);
% cactus_averaged = CACTUS_3D;
% clear CACTUS_3D;
% 
% %Load time-averaged data
% 
% load("data_CACTUS_averaged\cactus_averaged_pitch_0.mat")

%%  Flowfield inside the volume of the rotor (vertical velocity at different planes) - Y-X planes
% Fig. 13 of WES 2025: time-averaged vertical velocity w/U_inf from CACTUS on horizontal (X-Y) planes
% Z/D = 0.29, 0.1, -0.05, -0.14 viewed from above (red = upwash, blue = downwash). Each tile shows the tip
% diameter (dashed cylinder, radius 0.5 D), the local rotor diameter at that height (solid circle), the
% rotation direction (arrow) and an inset rendering of the rotor with the plane height in green.

% z_d_locations = [-0.2785, -0.1393, 0.2887, 0.5774]; %lower tip, lower mid-span, upper mid-span, upper tip
% Heights of the horizontal planes Z/D (upper mid-span, upper near root, lower near root, lower mid-span after flip).
z_d_locations = [-0.1393, -0.05, 0.1, 0.2887]; %lower mid-span, lower close to root, upper close to root, upper mid-span
z_d_locations = flip(z_d_locations);
% Rotor rendering for the insets (azimuth 0).
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, 0, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

% Unit cylinder of radius 0.5 (= tip radius in units of D) spanning the plotted heights, drawn dashed.
%Create a cylinder for the rotor to be represented
[x_cyl, y_cyl, z_cyl] = cylinder(0.5, 200);
z_cyl(1,:) = z_d_locations(1);
z_cyl(end, :) = z_d_locations(end);

%Plotting starts here
VerticalVelocity = figure('position', [50, 100, 475, 900]);
tcl = tiledlayout(4,1,'TileSpacing','tight', 'Padding','none');

for i = 1:length(z_d_locations)
    ax = nexttile(tcl);
    % Time-averaged vertical velocity w/U_inf (W is induced, but U_inf has no vertical component, so W = w).
    % NOTE: the end-of-line comment on this line is copied from the u/U_inf sections.
    vertical_vel = cactus_averaged.W/U;  % Adding 1 to give us the streamwise velocity from induced velocity

    %Slice to get the Y-X slices
    s_x = slice(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, vertical_vel, [], [], z_d_locations(i), "nearest");  % horizontal slice at Z/D = z_d_locations(i)
    hold on
    v = [0 90];
    [caz,cel] = view(v);
    ylim([-0.75, 0.75])
    yticks(-0.75:0.25:0.75)

    s_x.EdgeAlpha = 0;

    xlim([-0.5, 1.5])
    if i ~= 4
        xticklabels('');
    end
    grid off
    
    shading interp

    clim([-0.1, 0.1])

    cyl = surf(x_cyl, y_cyl, z_cyl, 'FaceColor','none', 'LineStyle','--');
    daspect([1 1 1])

    % Local rotor radius at this height [m]: r = r_root + |Z|*tan(cone), with root radius 0.25 m,
    % upper cone 30 deg and lower cone 50 deg measured from the vertical.
    %Plotting local diameter markers as well
    if z_d_locations(i) > 0
        local_r = z_d_locations(i)*D*tand(30) + 0.25;
    else
        local_r = abs(z_d_locations(i))*D*tand(50) + 0.25;
    end
    offset = z_d_locations(i)+0.1;  % draw the circle slightly above the slice so it is visible in the top view
    circ = circle(0, 0, local_r/D, offset);

    txt = sprintf('Z/D = %.2g', z_d_locations(i));
    text(1.55, 0.1, 1.25, txt, 'Interpreter','latex');

    if i == 1
        colormap(brewermap(51, '-RdBu'));
        cbar = colorbar;
        cbar.Layout.Tile = 'north';
        ylabel(cbar,'$\bar{w}/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
        clim([-0.1, 0.1])
        ylabel(tcl, 'Y/D [-]', 'Interpreter', 'latex');
        xlabel(tcl, 'X/D [-]', 'Interpreter', 'latex');
    end

    hold on
     
    % Curved arrow indicating the anti-clockwise rotation direction (circular_arrow.m, external helper).
    %Draw the arrow
    % Set values desired for first arrow
    radius = .1; % Height from top to bottom
    centre = [0 0];
    arrow_angle = 0; % Desired orientation angle in degrees
    angle = 225; % Anglebetween start and end of arrow
    direction = 0; % for CW enter 1, for CCW enter 0
    colour = 'k'; % Colour of arrow
    head_size = 10; % Arrow head size
    circular_arrow(ax, radius, centre, arrow_angle, angle, direction, colour, head_size);

    % Filled triangle used as an additional arrow head marker.
    p = nsidedpoly(3, 'Center', [-0.048 ,0.085], 'SideLength', 0.05);
    faces = [1 2 3];
    patch('faces', faces, 'Vertices', [p.Vertices [2; 2; 2;]], 'FaceColor', 'k');
    

    % Inset: side view of the rotor with a green line marking the current plane height.
    % height = vertical positions of the four inset axes in normalised figure units.
    % NOTE: phase_list(phase_search) here is 175 deg (left over from the averaging loop); it only sets the
    % azimuth of the rendered inset rotor.
    %Inset figure with the line
        height = [0.75, 0.53, 0.31, 0.085];
        x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);
        %X-Rotor tile
        ax_inset = axes('Position',[.85 height(i) .075 .075]);
        set(get(ax_inset, 'XAxis'), 'Visible', 'off');
        set(get(ax_inset, 'YAxis'), 'Visible', 'off');
        box off
        ax_inset.BoxStyle = 'full';
        set(ax_inset, 'layer', 'top')
    
        hold(ax_inset, 'on');     
        set(ax_inset, 'XColor', 'none','YColor','none', 'ZColor', 'none')
        grid off
        daspect([1 1 1])
        surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k')
        
        surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k')
        view(90, 0)
        
        plot3(zeros(10), linspace(-0.5,0.5,10), z_d_locations(i)*ones(10), Color=tud.dark_green, LineWidth=1.25)
        zlim([-0.75, 0.75])
        ylim([-0.5, 0.5])
        xticklabels("")
        yticklabels("")
        zticklabels("")

    set(ax,'TickLabelInterpreter', 'latex')
    
end

exportgraphics(VerticalVelocity, sprintf(append(path_figures,'vertical_velocity_time_averaged_updated.pdf')), 'Resolution', 600);


%%  Flowfield inside the volume of the rotor (vertical velocity at different planes) - Z-X planes
% Exploratory (not exported): time-averaged w/U_inf on vertical X-Z planes at Y/D = 0.5, 0.25, 0, -0.25, -0.5
% (side view), with dashed vertical lines at X/D = -0.5 and 0.5 marking the rotor's streamwise extent.

y_d_locations = [-0.5, -0.25, 0, 0.25, 0.5];
y_d_locations = flip(y_d_locations);
% reference heights Z/D: lower tip, lower mid-span, upper mid-span, upper tip (only the extremes are used)
z_d_locations = [-0.2785, -0.1393, 0.2887, 0.5774]; %lower tip, lower mid-span, upper mid-span, upper tip
z_d_locations = flip(z_d_locations);
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, 0, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

%Plotting starts here
VerticalVelocity = figure('position', [50, 5, 475, 950]);
tcl = tiledlayout(5,1,'TileSpacing','tight', 'Padding','none');

for i = 1:length(y_d_locations)
    ax = nexttile(tcl);
    % w/U_inf (the end-of-line comment is copied from the u/U_inf sections).
    vertical_vel = cactus_averaged.W/U;  % Adding 1 to give us the streamwise velocity from induced velocity
    %Slice to get the Z-X slices
    s_x = slice(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, vertical_vel, [], y_d_locations(i), [], "nearest");
    hold on
    v = [0 0];
    [caz,cel] = view(v);


    s_x.EdgeAlpha = 0;

    xlim([-0.5, 1.5])
    zlim([-0.5, 0.75])
    zticks(-0.5:0.25:0.75)

    if i ~= 4
        xticklabels('');
    end
    grid off
    
    shading interp

    clim([-0.3, 0.3])

    plot3(-0.5*ones(10), -0.75*ones(10), linspace(z_d_locations(1),z_d_locations(end),10), Color=tud.black, LineWidth=1.25, LineStyle='--')
    plot3(0.5*ones(10), -0.75*ones(10), linspace(z_d_locations(1),z_d_locations(end),10), Color=tud.black, LineWidth=1.25, LineStyle='--')

    daspect([1 1 1])

    txt = sprintf('Y/D = %.2g', y_d_locations(i));
    text(1.6, 1.25, 0, txt, 'Interpreter','latex');

    set(ax,'TickLabelInterpreter', 'latex')

    % exportgraphics(IsometricVorticityContour, sprintf(append(path_figures,'isometric_vort_contour_azimuth_%g.pdf'),phase_list(phase_search)), 'Resolution', 600);
end

colormap(brewermap(51, '-RdBu'));
cbar = colorbar;
cbar.Layout.Tile = 'north';
ylabel(cbar,'$\bar{w}/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
clim([-0.3, 0.3])
ylabel(tcl, 'Z/D', 'Interpreter', 'latex');
xlabel(tcl, 'X/D', 'Interpreter', 'latex');

%%  Flowfield inside the volume of the rotor - Y-Z planes
% Exploratory (not exported): time-averaged w/U_inf on cross-flow Y-Z planes at X/D = 0.5, 1, 1.25 in the wake,
% with the projected frontal-area outline.

x_d_locations = [0.5, 1, 1.25];
% y_d_locations = flip(y_d_locations);
% z_d_locations = [-0.2785, -0.1393, 0.2887, 0.5774]; %lower tip, lower mid-span, upper mid-span, upper tip
% z_d_locations = flip(z_d_locations);
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, 0, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

%Plotting starts here
VerticalVelocity = figure('position', [50, 5, 800, 800]);
tcl = tiledlayout(3,1,'TileSpacing','tight', 'Padding','none');

for i = 1:length(x_d_locations)
    ax = nexttile(tcl);
    vertical_vel = cactus_averaged.W/U;  % Adding 1 to give us the streamwise velocity from induced velocity
    %Slice to get the Z-X slices
    s_x = slice(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, vertical_vel, x_d_locations(i), [], [], "nearest");
    hold on
    v = [90 0];
    [caz,cel] = view(v);


    s_x.EdgeAlpha = 0;

    xlim([-0.5, 1.5])
    zlim([-0.5, 0.75])
    zticks(-0.5:0.25:0.75)

    if i ~= 4
        xticklabels('');
    end
    grid off
    
    shading interp

    clim([-0.3, 0.3])

    plot3([x_d_locations(i), x_d_locations(i), x_d_locations(i), x_d_locations(i), x_d_locations(i), x_d_locations(i), x_d_locations(i)], ...
        [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25) 

    daspect([1 1 1])

    txt = sprintf('X/D = %.2g', x_d_locations(i));
    text(1.6, 1.25, 0, txt, 'Interpreter','latex');

    set(ax,'TickLabelInterpreter', 'latex')

    % exportgraphics(IsometricVorticityContour, sprintf(append(path_figures,'isometric_vort_contour_azimuth_%g.pdf'),phase_list(phase_search)), 'Resolution', 600);
end

colormap(brewermap(51, '-RdBu'));
cbar = colorbar;
cbar.Layout.Tile = 'north';
ylabel(cbar,'$\bar{w}/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
clim([-0.3, 0.3])
ylabel(tcl, 'Z/D', 'Interpreter', 'latex');
xlabel(tcl, 'X/D', 'Interpreter', 'latex');

%% Time-averaged isosurfaces
% Exploratory: isosurfaces of the time-averaged vorticity omega_x*D/U_inf and omega_y*D/U_inf at +-3,
% and the Q-criterion of the time-averaged total velocity field.

x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

%Get the isosurfaces of the vorticity in x
Vortx_iso_positive = isosurface(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, cactus_averaged.vortx*D/U, 3);
Vortx_iso_negative = isosurface(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, cactus_averaged.vortx*D/U, -3);   

%Get the isosurfaces of the vorticity in y
Vorty_iso_positive = isosurface(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, cactus_averaged.vorty*D/U, 3);
Vorty_iso_negative = isosurface(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, cactus_averaged.vorty*D/U, -3);  
% % 
% %Get the isosurfaces of the vorticity in z
% Vortz_iso_positive = isosurface(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, cactus_averaged.vortz*D/U, 5);
% Vortz_iso_negative = isosurface(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, cactus_averaged.vortz*D/U, -5); 

% Q-criterion (nominally Q = 0.5*(||Omega||^2 - ||S||^2), Q > 0 where rotation dominates strain) of the
% time-averaged velocity field normalised by U_inf (u/U_inf = U/U_inf + 1; adding the uniform freestream does
% not change the gradients), computed with computeQCriterion.m. The last three arguments are hard-coded and
% used as grid spacings in x, y, z [m] (not checked here against cactus_averaged.x/y/z); with non-dimensional
% velocities and lengths in metres Q is in 1/m^2.
% NOTE: Q as returned by computeQCriterion.m differs from the textbook value: (1) it passes one scalar spacing
% per velocity component to gradient() (grid_x for all derivatives of U, grid_y for V, grid_z for W) although
% the spacings differ by direction; (2) its rotation term is half the full ||Omega||^2. See the header of
% computeQCriterion.m. The isosurface level used below (0.1) applies to Q as computed there. Note also that
% this is Q of the mean field, not the mean of the instantaneous Q.
Q_criterion = computeQCriterion(cactus_averaged.U/U + 1, cactus_averaged.V/U, cactus_averaged.W/U, 0.0248, 0.0198, 0.0149);

%% Plot Q-criterion from CACTUS
% Exploratory: isosurface Q = 0.1 of the time-averaged field around a rendering of the rotor (not exported).

QCriterionPlot = figure('renderer','OpenGL');

surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k')

surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k')

p = patch(isosurface(cactus_averaged.x/D, cactus_averaged.y/D, cactus_averaged.z/D, Q_criterion, 0.1));
set(p,'FaceColor',tud.cyan);  %Red
set(p,'FaceAlpha',0.25);
set(p,'EdgeColor','none');
hold on
v = [3.5 -5 2];
[caz,cel] = view(v);

camlight
lighting gouraud

zlim([-1, 1])
xlim([-0.5, 2])
ylim([-0.5, 0.5])

%% Plot isosurfaces from CACTUS
% Exploratory: isosurfaces of time-averaged omega_x*D/U_inf (left) and omega_y*D/U_inf (right) at +-3
% (red positive, blue negative) around the rotor rendering (not exported).


IsoSurfaces = figure('renderer','OpenGL');

tcl = tiledlayout(1,2, TileSpacing='tight', Padding='tight');

ax1 = nexttile(tcl);  %For the X-vortices
surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k')

surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k')

p = patch(Vortx_iso_positive);
set(p,'FaceColor',tud.red);  %Red
set(p,'FaceAlpha',0.55);
set(p,'EdgeColor','none');
hold on


p = patch(Vortx_iso_negative);
set(p,'FaceColor',tud.blue);  %Red
set(p,'FaceAlpha',0.55);
set(p,'EdgeColor','none');
hold on



v = [3.5 -5 2];
[caz,cel] = view(v);

camlight
lighting gouraud

zlim([-1, 1])
xlim([-0.5, 2])
ylim([-0.5, 0.5])
title('$\omega_x D/U_{\infty}$', Interpreter='latex')



ax2 = nexttile(tcl); %For the Y-vortices
surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k')

surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k')

p = patch(Vorty_iso_positive);
    set(p,'FaceColor',tud.red);  %Red
    set(p,'FaceAlpha',0.55);
    set(p,'EdgeColor','none');
    hold on

p = patch(Vorty_iso_negative);
    set(p,'FaceColor',tud.blue);  %Red
    set(p,'FaceAlpha',0.55);
    set(p,'EdgeColor','none');
    hold on

v = [3.5 -5 2];
[caz,cel] = view(v);

camlight
lighting gouraud

zlim([-1, 1])
xlim([-0.5, 2])
ylim([-0.5, 0.5])
title('$\omega_y D/U_{\infty}$', Interpreter='latex')



% ax3 = nexttile(tcl); %For the Z-vortices
% surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
% hold on               
% daspect([1 1 1])
% surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k')
% surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k')
% 
% surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k')
% surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k')
% surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k')
% surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k')
% 
% p = patch(Vortz_iso_positive);
%     set(p,'FaceColor',tud.red);  %Red
%     set(p,'FaceAlpha',0.55);
%     set(p,'EdgeColor','none');
%     hold on
% 
% p = patch(Vortz_iso_negative);
%     set(p,'FaceColor',tud.blue);  %Red
%     set(p,'FaceAlpha',0.55);
%     set(p,'EdgeColor','none');
%     hold on
% 
% v = [3.5 -5 2];
% [caz,cel] = view(v);
% 
% camlight
% lighting gouraud
% title('$\omega_z D/U_{\infty}$', Interpreter='latex')
zlim([-1, 1])
xlim([-0.5, 2])
ylim([-0.5, 0.5])
% title(tcl, sprintf('Azimuth = %g', phase_list(phase_search)));

colormap(brewermap(11,'-RdBu'))
cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
colorbarpos(1) = 0.89;
colorbarpos(2) = 0.275;
%colorbarpos(4)=colorbarpos(4)*0.3;
% ylabel(cbar,'$\overline{\omega}_x D/U_{\infty}$[-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([-5, 5])

%% Read CACTUS file data for all cases
% Blade-load post-processing of the final CACTUS setup (blade element output). Constants:
rho = 1.225;  % air density used to dimensionalise CACTUS loads [kg/m^3]; cancels in F/(0.5*rho*U^2*A) (paper Table 1: 1.207)
pitch = 0;  % pitch offset beta of this run [deg] (passed to ReadCACTUSFile to rotate upper-blade loads)
Nel = 36;  % number of blade elements of blade 1 (upper + lower blade together) in the CACTUS output; 36 is the value used (author-confirmed)
azimuthal_resolution = 72;  % number of azimuthal steps per revolution of this run
Area = 1.287;  % rotor frontal area A [m^2] (Table 1)
F_non_dim = (0.5*rho*U^2*Area);  % force normalisation 0.5*rho*U_inf^2*A [N]
cross_beam_length = 0.5;  % cross-beam length [m] (root-to-root), used for the spanwise coordinate in ReadCACTUSFile

%% Read CACTUS file for case with larger azimuthal discretization
% Read the CACTUS element data of the final setup: 72 azimuthal steps, LB dynamic stall, XFOIL polars at
% Re = 80k with Ncrit = 4 (folder name). NOTE: hard-coded absolute Windows path.
path_cactus_72_theta_DS = 'D:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N4\';
filenameCACTUS = append(path_cactus_72_theta_DS, 'xrotor_U4_TSR40_pitch_0_ElementData.csv');
filenamePowerCACTUS = append(path_cactus_72_theta_DS, 'xrotor_U4_TSR40_pitch_0_RevData.csv');
filenameTurbDefCACTUS = append(path_cactus_72_theta_DS, 'ScaledXRot_Pitch0.000000.geom');

% ReadCACTUSFile returns, for blade 1 only (rows = elements in CACTUS element order; this script assumes the
% lower-blade elements come first, as implied by the Span_coord construction in ReadCACTUSFile.m, i.e. lower tip -> root
% -> upper tip; the author recalls the CACTUS order as top to bottom (upper
% blade first) - check the .geom file; columns = azimuth over the last revolution, first column duplicated at 360 deg):
%   Azimuth [deg], AoA alpha [deg], ZCoord element height [m], NormalForce F_n and TangentialForce F_t per unit
%   span [N/m] (F_n sign: CACTUS default convention for the element output, author-confirmed; positive away from the rotation axis according to the paper,
%   Fig. 12 caption), Ur = relative velocity / U_inf [-],
%   Span = spanwise distance of each element from the blade root [m], Radius = local radius [m],
%   El_Len = element span length [m], Induction_U/V/W = induced velocity at the element (normalised by U_inf),
%   CP, CT = power and thrust coefficients of the last revolution, Span_coordinate = signed spanwise
%   coordinate [m] (negative on the lower blade, positive on the upper blade).
% Read CACTUS Data and make moments
[cactus.Azimuth,cactus.AoA,cactus.ZCoord,cactus.NormalForce,cactus.TangentialForce,...
    cactus.Ur,cactus.Span,cactus.Radius, cactus.El_Len, cactus.Induction_U, cactus.Induction_V, ...
    cactus.Induction_W, cactus.CP, cactus.CT, cactus.Span_coordinate] = ...
    ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho, Nel, D/2, U, pitch, azimuthal_resolution, cross_beam_length); 

cactus.UpperMask = cactus.ZCoord(:,1) > 0;  % true for elements on the upper blade (Z > 0)
% VA is an (unused) per-element inclination angle placeholder; it is all zeros, so cos(VA) = 1 below.
cactus.VA = cactus.ZCoord(:,1) * 0;
cactus.VA(~cactus.UpperMask) = 0;
cactus.Torque = (cactus.TangentialForce).*cactus.Radius;  % torque per unit span [N]: F_t * local radius
% Projection of the sectional blade force on the streamwise direction as coded [N/m]:
% T' = -F_t*cos(theta) + F_n*cos(VA)*sin(theta), with VA = 0.
% NOTE: (1) F_n acts perpendicular to the coned blade, so only F_n*cos(cone angle) (30 deg upper, 50 deg lower,
% from the vertical) lies in the horizontal plane; with VA = 0 this factor is omitted. (2) The sign of the F_n
% term depends on the F_n sign convention (CACTUS default) and the azimuth origin: for F_n positive away from the axis (paper,
% Fig. 12) and theta = 90 deg at the most upwind position, the outward normal there points upstream and the
% term would be -F_n*sin(theta). Not verified against the CACTUS output; Thrust/Thrust_integrated are not
% used in any figure of this script.
cactus.Thrust = -cactus.TangentialForce .* cosd(cactus.Azimuth) + cactus.NormalForce .* cos(cactus.VA) .* sind(cactus.Azimuth);
cactus.NormalMom = cactus.NormalForce .* cactus.Span;  % normal-force moment about the blade root per unit span [N]

% Blade-integrated quantities (sum over all elements of blade 1, upper + lower) vs azimuth:
% torque [N m], thrust [N], tangential and normal force [N].
cactus.Torque_integrated = sum(cactus.El_Len.*cactus.Torque);
cactus.Thrust_integrated =  sum(cactus.El_Len.*cactus.Thrust);
cactus.TangentialForce_integrated =  sum(cactus.El_Len.*cactus.TangentialForce);
cactus.NormalForce_integrated =  sum(cactus.El_Len.*cactus.NormalForce);

% Integrated normal force of the upper and lower halves of blade 1 separately [N].
%Integrate the blade loads separately
cactus.NormalForce_upper_int = sum(cactus.El_Len(cactus.UpperMask).*cactus.NormalForce(cactus.UpperMask, :));
cactus.NormalForce_lower_int = sum(cactus.El_Len(~cactus.UpperMask).*cactus.NormalForce(~cactus.UpperMask, :));


% keep the final-setup (72 azimuth, DS, Re 80k, Ncrit 4) loads under a descriptive name
cactus_72_theta_DS = cactus; %Stores the values for the default 

clear cactus


%% Contour plot to show the spanwise distribution of normal loads
% Fig. 12 of WES 2025 (forces_integrated_variation_updated.pdf), 2x2 tiles:
%   (a) top: spanwise normal force F_n/(0.5*rho*U_inf^2*A) of blade 1 vs azimuth theta and height Z/D;
%       bottom: blade-integrated F_n and F_t (upper + lower halves) normalised the same way;
%   (b) top: angle of attack alpha [deg] vs theta and Z/D; bottom: alpha vs theta at Z/D = 0.29, 0.1, -0.05, -0.14.

%Accounting for the different azimuthal resolution
azimuth_72 = cactus_72_theta_DS.Azimuth(1,:);  % azimuth vector theta [deg] (73 values, 0 to 360)
% Signed span coordinate normalised by its largest upper-blade value, i.e. the span position of the outermost
% upper element as returned by ReadCACTUSFile (about 1 m, the upper blade span; slightly less if CACTUS
% reports element centres).
span_72 = cactus_72_theta_DS.Span_coordinate/max(cactus_72_theta_DS.Span_coordinate);

% Convert span to height: Z = s*cos(cone), upper blades coned 30 deg, lower 50 deg from the vertical. Here s is
% the NORMALISED span, so the result equals the height in metres only to the extent that the normalising
% length is 1 m (see above; the lower blade is normalised by the same upper-blade length). It is divided by D
% below to give Z/D, so the Z/D axis of Fig. 12 is approximate at the per-cent level.
h1 = span_72(span_72>0).*cosd(30);
h2 = span_72(span_72<0).*cosd(50);

height_72 = [h2; h1];  % element heights, lower blade first (rows of the force matrices are ordered lower -> upper)

[azimuth_72, height_72] = meshgrid(azimuth_72,height_72);

%Plotting 
Forces = figure('position', [50, 50, 900, 550],'renderer','Painters');
tcl = tiledlayout(2, 2, TileSpacing='tight', Padding='compact');

%Spanwise variation
ax1 = nexttile(1);
force = cactus_72_theta_DS.NormalForce;  % spanwise normal force per unit span [N/m]
h = surf(azimuth_72, height_72/D, force/F_non_dim, 'edgealpha', 0);  % colour = F_n/(0.5*rho*U_inf^2*A) [1/m], i.e. per-unit-span force normalised by the rotor reference force
xlim([0,360])
ylim([-0.275, 0.6])
shading interp
hold on
z_max = max(max(get(h,'ZData')));  % top of the surface, used to draw annotations above it in the 2-D view
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')  % dashed line at Z = 0 separating upper and lower blades
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 9)
xticks([0:90:360])
xticklabels([])
yticks([-0.2:0.2:0.6])
caxis([-1, 1])
view(2)
ylabel('Z/D [-]', Interpreter='latex')
grid on

colormap(brewermap(51,'-RdBu'))
cbar = colorbar('northoutside');
cbar.AxisLocation = 'out';
ylabel(cbar,'Normal force [-]', 'interpreter', 'latex', 'FontSize', 12)
caxis([-1, 1])

text(10, 0.9, z_max, '(a)', 'FontSize', 12)


% Blade-integrated normal (solid) and tangential (dashed) force of blade 1 vs azimuth.
%Integrated plot
ax2 = nexttile(3);
plot(cactus_72_theta_DS.Azimuth(1,:),cactus_72_theta_DS.NormalForce_integrated/F_non_dim,'linewidth',1,'displayname','Normal force','color',colour.black)
hold on
plot(cactus_72_theta_DS.Azimuth(1,:),cactus_72_theta_DS.TangentialForce_integrated/F_non_dim, '--', 'linewidth',1,'displayname','Tangential force','color',colour.black)
legend('location','best')
xlabel('Azimuth $\theta$ [deg]', Interpreter='latex')
ylabel('$\frac{F}{\frac{1}{2}\rho U_{\infty}^{2} A}$ [-]', 'interpreter', 'latex', 'fontsize', 12)
xlim([0,360])
ylim([-0.8, 1.2])
xticks([0:90:360])
% xticklabels([])
yticks([-0.8:0.4:1.2]);
grid on


% Angle-of-attack contour alpha(theta, Z/D) of blade 1.
%Alpha
%Accounting for the different azimuthal resolution
azimuth_72 = cactus_72_theta_DS.Azimuth(1,:);
span_72 = cactus_72_theta_DS.Span_coordinate/max(cactus_72_theta_DS.Span_coordinate);

h1 = span_72(span_72>=0).*cosd(30);
h2 = span_72(span_72<0).*cosd(50);

%Plotting 
% Alpha = figure('position', [50, 50, 475, 550],'renderer','Painters');
% tcl = tiledlayout(2, 1, TileSpacing='tight', Padding='compact');
ax3 = nexttile(2);
height_72 = [h2; h1]/D;
[azimuth_72, height_72] = meshgrid(azimuth_72,height_72);
%Spanwise variation
alpha = cactus_72_theta_DS.AoA;
h = surf(azimuth_72, height_72, alpha, 'edgealpha', 0);
xlim([0,360])
ylim([-0.275, 0.6])
shading interp
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 9)
xticks([0:90:360])
xticklabels([]);
yticks([-0.2:0.2:0.6])
yticklabels([]);
caxis([-30, 30])
view(2)
% ylabel('Z/D', Interpreter='latex')
grid on


colormap(brewermap(51,'-RdBu'))
cbar = colorbar('northoutside');
cbar.AxisLocation = 'out';
ylabel(cbar,'$\alpha$ [deg]', 'interpreter', 'latex', 'FontSize', 12)
caxis([-30, 30])
text(10, 0.9, z_max, '(b)', 'FontSize', 12)


% alpha vs theta at the four heights of Fig. 13 (nearest element to each Z/D).
ax4 = nexttile(4);
z_d_locations = [-0.1393, -0.05, 0.1, 0.2887]; %lower mid-span, lower close to root, upper close to root, upper mid-span
z_d_locations = flip(z_d_locations);
height_72 = [h2; h1]/D;
c = [colour.dark_blue; colour.light_blue; colour.light_orange; colour.orange];
for i = 1:length(z_d_locations)
    [~, index] = min(abs(height_72 - z_d_locations(i)));

    alpha = cactus_72_theta_DS.AoA(index,:);

    plot(azimuth_72(1,:), alpha, 'DisplayName',sprintf('Z/D = %.2g', z_d_locations(i)), Color=c(i,:))
    hold on
end
ylabel('$\alpha$ [deg]', 'interpreter', 'latex')
xlabel('Azimuth $\theta$ [deg]', Interpreter='latex')
xlim([0,360])
xticks([0:90:360])
grid on

legend()

exportgraphics(Forces, sprintf(append(path_figures,'forces_integrated_variation_updated.pdf')), 'Resolution', 600);


%% Plot of slope of normal force
% Exploratory (not exported): azimuthal derivative dF_n/dtheta [N/m/deg] at Z/D = 0.1 and -0.05 and of the
% blade-integrated upper/lower normal force [N/deg] (a rate of change of blade loading, which is what drives
% shed vorticity; cf. the discussion of shed vortices near the root in Sect. 4.3 of the paper).

%Accounting for the different azimuthal resolution
azimuth_72 = cactus_72_theta_DS.Azimuth(1,:);
span_72 = cactus_72_theta_DS.Span_coordinate/max(cactus_72_theta_DS.Span_coordinate);

h1 = span_72(span_72>0).*cosd(30);
h2 = span_72(span_72<0).*cosd(50);

height_72 = [h2; h1]/D;
% 
% [azimuth_72, height_72] = meshgrid(azimuth_72,height_72);

z_d_locations = [-0.1393, -0.05, 0.1, 0.2887]; %lower mid-span, lower close to root, upper close to root, upper mid-span
z_d_locations = flip(z_d_locations);

z_loc = [0.1, -0.05];  % heights Z/D near the upper and lower roots

%Normal force difference plot
Derivative_force = figure('renderer','Painters');

%Get the d(Fn)/d(theta) at different said height locations of the rotor
for i = 1:2
    [~, index] = min(abs(height_72 - z_loc(i)));

    force = cactus_72_theta_DS.NormalForce(index,:);
    % Forward difference dF_n/dtheta (one value fewer than azimuths).
    derivative = diff(force)./diff(azimuth_72);
    average(i) = mean(derivative);  % mean slope over the revolution (not used further)
    handle = plot(azimuth_72(1:end-1), derivative, 'DisplayName',sprintf('Z/D = %g', z_loc(i)));
    if i==2
        handle.LineWidth = 1.5;
    end
    hold on
end


force_up = cactus_72_theta_DS.NormalForce_upper_int;
force_low = cactus_72_theta_DS.NormalForce_lower_int;
derivative_up = diff(force_up)./diff(azimuth_72);
derivative_low = diff(force_low)./diff(azimuth_72);

plot(azimuth_72(1:end-1), derivative_up, 'DisplayName','Blade integrated - upper')
hold on
plot(azimuth_72(1:end-1), derivative_low, 'DisplayName','Blade integrated - low')
xticks([0:45:360])
xlim([0, 360])
ylabel('$\partial F_N/\partial \theta$', 'interpreter', 'latex')
xlabel('Azimuth $\theta$ [deg]', Interpreter='latex')
legend()


%% Plot AoA
% Exploratory: same alpha contour and alpha(theta) lines as Fig. 12(b) as a stand-alone figure (alpha_variation.pdf).
%Accounting for the different azimuthal resolution
azimuth_72 = cactus_72_theta_DS.Azimuth(1,:);
span_72 = cactus_72_theta_DS.Span_coordinate/max(cactus_72_theta_DS.Span_coordinate);

h1 = span_72(span_72>=0).*cosd(30);
h2 = span_72(span_72<0).*cosd(50);

%Plotting 
Alpha = figure('position', [50, 50, 475, 550],'renderer','Painters');
tcl = tiledlayout(2, 1, TileSpacing='tight', Padding='compact');
ax1 = nexttile(tcl);
height_72 = [h2; h1]/D;
[azimuth_72, height_72] = meshgrid(azimuth_72,height_72);
%Spanwise variation
alpha = cactus_72_theta_DS.AoA;
h = surf(azimuth_72, height_72, alpha, 'edgealpha', 0);
xlim([0,360])
ylim([-0.275, 0.6])
shading interp
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 9)
xticks([0:90:360])
xticklabels([]);
yticks([-0.2:0.2:0.6])
caxis([-30, 30])
view(2)
ylabel('Z/D', Interpreter='latex')
grid on


colormap(brewermap(51,'-RdBu'))
cbar = colorbar('northoutside');
cbar.AxisLocation = 'out';
ylabel(cbar,'$\alpha$ [deg]', 'interpreter', 'latex', 'FontSize', 12)
caxis([-30, 30])

ax2 = nexttile(tcl);
z_d_locations = [-0.1393, -0.05, 0.1, 0.2887]; %lower mid-span, lower close to root, upper close to root, upper mid-span
z_d_locations = flip(z_d_locations);
height_72 = [h2; h1]/D;
c = [colour.dark_blue; colour.light_blue; colour.light_orange; colour.orange];
for i = 1:length(z_d_locations)
    [~, index] = min(abs(height_72 - z_d_locations(i)));

    alpha = cactus_72_theta_DS.AoA(index,:);

    plot(azimuth_72(1,:), alpha, 'DisplayName',sprintf('Z/D = %g', z_d_locations(i)), Color=c(i,:))
    hold on
end
ylabel('$\alpha$ [deg]', 'interpreter', 'latex')
xlabel('Azimuth $\theta$ [deg]', Interpreter='latex')
xlim([0,360])
xticks([0:90:360])

legend()

exportgraphics(Alpha, sprintf(append(path_figures,'alpha_variation.pdf')), 'Resolution', 600);

%% Extracted theta values (degrees)
% Exploratory: digitised reference curve of bound circulation vs azimuth and its derivative dGamma/dtheta.
% Source of the values is not stated in the code (labelled 'Delphine').
theta_delph = [0, 20, 40, 60, 80, 100, 120, 140, 160, 180, ...  % azimuth [deg]
                  200, 220, 240, 260, 280, 300, 320, 340, 360];

%Extracted circulation values (m²/s)
circulation_delph = [0.0, 0.05, 0.12, 0.18, 0.24, 0.27, 0.20, 0.10, 0.0, -0.05, ...  % circulation Gamma [m^2/s]
                        -0.15, -0.18, -0.12, -0.08, -0.05, -0.02, 0.02, 0.08, 0.12];


derivative_delph = diff(circulation_delph)./diff(theta_delph);
figure()
plot(theta_delph(1:end-1), derivative_delph, 'DisplayName','Delphine')
legend()

%% Plot Cl vs theta
% Exploratory: lift and drag coefficients of each element obtained by interpolating the polar file at the
% CACTUS angle of attack (interpolate_Cl_Cd.m, linear between nearest tabulated alphas).
% Polar columns: alpha [deg], C_l, C_d. NOTE: the file name suggests Re = 1.5e5 (or 1.5e6), not the 8.1e4
% polar used in CACTUS; the comment 'from turbinesfoam' below is a leftover.
data = readmatrix('polars/NACA_0021_single_15e5.dat');

alpha_file = data(:,1);
cl_file = data(:,2);
cd_file = data(:,3);

alpha_cactus = cactus_72_theta_DS.AoA;  % angle of attack alpha [deg], elements x azimuth

%Interpolates and finds Cl and Cd corresponding to the alpha value output
    %from turbinesfoam
for i = 1:length(alpha_cactus(:,1))
    for j = 1:length(alpha_cactus(1,:))
        cl_cactus(i, j) = interpolate_Cl_Cd(alpha_file, cl_file, alpha_cactus(i,j));
        cd_cactus(i, j) = interpolate_Cl_Cd(alpha_file, cd_file, alpha_cactus(i,j));
    end
end

%% Plot CL
% Exploratory: C_L(theta, Z/D) contour and C_L(theta) at four heights (not exported).
%Accounting for the different azimuthal resolution
azimuth_72 = cactus_72_theta_DS.Azimuth(1,:);
span_72 = cactus_72_theta_DS.Span_coordinate/max(cactus_72_theta_DS.Span_coordinate);

h1 = span_72(span_72>=0).*cosd(30);
h2 = span_72(span_72<0).*cosd(50);

%Plotting 
Lift = figure('position', [50, 50, 475, 550],'renderer','Painters');
tcl = tiledlayout(2, 1, TileSpacing='tight', Padding='compact');
ax1 = nexttile(tcl);
height_72 = [h2; h1]/D;
[azimuth_72, height_72] = meshgrid(azimuth_72,height_72);
%Spanwise variation
h = surf(azimuth_72, height_72, cl_cactus, 'edgealpha', 0);
xlim([0,360])
ylim([-0.275, 0.6])
shading interp
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 9)
xticks([0:90:360])
xticklabels([]);
yticks([-0.2:0.2:0.6])
caxis([-1.5, 1.5])
view(2)
ylabel('Z/D', Interpreter='latex')
grid on


colormap(brewermap(51,'-RdBu'))
cbar = colorbar('northoutside');
cbar.AxisLocation = 'out';
ylabel(cbar,'$C_L$ [-]', 'interpreter', 'latex', 'FontSize', 12)
caxis([-1.5, 1.5])

ax2 = nexttile(tcl);
% Heights scaled by 1.8 relative to the Fig. 13 planes (reason not documented).
z_d_locations = 1.8*[-0.1393, -0.05, 0.1, 0.2887]; %lower mid-span, lower close to root, upper close to root, upper mid-span
z_d_locations = flip(z_d_locations);
height_72 = [h2; h1]/D;
c = [colour.dark_blue; colour.light_blue; colour.light_orange; colour.orange];
for i = 1:length(z_d_locations)
    [~, index] = min(abs(height_72 - z_d_locations(i)));

    cl = cl_cactus(index,:);

    plot(azimuth_72(1,:), cl, 'DisplayName',sprintf('Z/D = %g', z_d_locations(i)), Color=c(i,:))
    hold on
end
ylabel('$C_L$ [-]', 'interpreter', 'latex')
xlabel('Azimuth $\theta$ [deg]', Interpreter='latex')
xlim([0,360])
xticks([0:90:360])

legend()


%% Plot of slope of CL
% Exploratory: azimuthal derivative of C_L*c*V_rel (proportional to the bound circulation Gamma = 0.5*C_L*c*V_rel)
% at four heights. NOTE: Ur is V_rel/U_inf, so the quantity is in units of m (per U_inf) per degree.

%Accounting for the different azimuthal resolution
azimuth_72 = cactus_72_theta_DS.Azimuth(1,:);
span_72 = cactus_72_theta_DS.Span_coordinate/max(cactus_72_theta_DS.Span_coordinate);

h1 = span_72(span_72>0).*cosd(30);
h2 = span_72(span_72<0).*cosd(50);

height_72 = [h2; h1]/D;
% 
% [azimuth_72, height_72] = meshgrid(azimuth_72,height_72);

z_d_locations = [-0.1393, -0.05, 0.1, 0.2887]; %lower mid-span, lower close to root, upper close to root, upper mid-span
z_d_locations = flip(z_d_locations);

z_loc = z_d_locations*1.8;

%Normal Cl difference plot
Derivative_lift = figure('renderer','Painters');

%Get the d(Cl*Vrel*c)/d(theta) at different said height locations of the rotor
for i = 1:length(z_loc)
    [~, index] = min(abs(height_72 - z_loc(i)));

    cl = cl_cactus(index,:);
    vrel = cactus_72_theta_DS.Ur(index,:);
    derivative = diff(cl.*vrel*chord)./diff(azimuth_72);
    average(i) = mean(derivative);
    handle = plot(azimuth_72(1:end-1), derivative, 'DisplayName',sprintf('Z/D = %g', z_loc(i)));
    if i==2
        handle.LineWidth = 1.5;
    end
    hold on
end


% force_up = cactus_72_theta_DS.NormalForce_upper_int;
% force_low = cactus_72_theta_DS.NormalForce_lower_int;
% derivative_up = diff(force_up)./diff(azimuth_72);
% derivative_low = diff(force_low)./diff(azimuth_72);

% plot(azimuth_72(1:end-1), derivative_up, 'DisplayName','Blade integrated - upper')
% hold on
% plot(azimuth_72(1:end-1), derivative_low, 'DisplayName','Blade integrated - low')
xticks([0:45:360])
xlim([0, 360])
ylabel('$\partial (C_L c V_{rel})/\partial \theta$', 'interpreter', 'latex')
xlabel('Azimuth $\theta$ [deg]', Interpreter='latex')
legend()
grid on