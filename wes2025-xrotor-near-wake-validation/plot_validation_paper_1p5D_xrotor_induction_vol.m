% plot_validation_paper_1p5D_xrotor_induction_vol.m - exploratory plots of the CACTUS flow field inside the
% induction volume of the 1.5 m lab-scale X-Rotor (non-pitched case) for WES 2025 (Giri Ajay, Bensason,
% De Tavernier, Wind Energ. Sci. 10, 1829-1847). Sections (run individually, see NOTEs):
%   1. u/U_inf contours on the PIV planes X/D = -0.27, -0.067, 0.067, 0.27, 0.43, CACTUS vs. PIV, per azimuth
%      -> figures/vel_contour_x_d_<X/D>_theta_<deg>.png  (working version of WES 2025 Fig. 6)
%   2. omega_x*D/U_inf contours, same planes -> figures/vort_contour_x_d_<X/D>_theta_<deg>.png  (cf. Fig. 7)
%   3. Q-criterion isosurface (Q = 3) of the CACTUS field at theta = 175 deg (computeQCriterion.m)
%   4. vorticity isosurfaces omega_x, omega_y, omega_z * D/U_inf = +-5 in a 1 x 3 layout
%   5. animation of omega_x isosurfaces over azimuth -> figures_publication/Isosurface_animation(.avi)
%   6. animation of Q-criterion isosurfaces (Q = 0.5) -> figures_publication/Q_criterion_animation_smallest(.avi)
% Inputs (relative paths):
%   data_CACTUS_discrete/ and data_CACTUS_discrete_dynamic_stall_72_azimuth/CACTUS_3D_azimuth_<deg>_pitch_<deg>.mat
%      (struct CACTUS_3D from create_CACTUS_field_data_structures.m: x, y, z [m], U, V, W induced [m/s],
%      vortx, vorty, vortz [1/s], meshgrid layout)
%   Experimental_data_DBensason/Stitched_flow_fields_share/Phase_<deg>_x_<mm>.txt : stitched PIV planes,
%      801 x 801 points; columns 1-3 x, y, z / R, 4 u/U_inf, 7 omega_x (the code multiplies it by U_inf/c, which implies that the
%      file stores omega_x*c/U_inf)
%   colour.mat, tud.mat; brewermap.m (colormap, third-party)
% Depends on: create_XROTOR_3D.m, computeQCriterion.m.
% NOTE: (a) sections 1-2 loop over phase_list = 0:5:175 but PIV files exist only for the measured azimuths
% (0, 45, 90, 135 deg), so readmatrix fails for other phases; (b) section 2 indexes CACTUS_3D(phase_search,
% pitch_search) although the loaded CACTUS_3D is a single struct (works only for index 1,1) and re-uses the file
% last loaded in section 1; (c) section 4 uses Vortx/Vorty/Vortz_iso_* variables that are not created before it
% in this file (Vortx_iso_* is created only in section 5), so it must be run after defining them by hand.
%% Script to do all the necessary plotting required for this validation paper

clear all

%% Load the colour stuff

load colour.mat
load tud.mat

% Case constants (WES 2025 Table 1).
%% Load constants
D = 1.5;  % rotor (tip) diameter D [m]
U = 4;  % freestream velocity U_inf [m/s]
chord = 0.075;  % blade chord c [m]
time_step = 72;  % CACTUS time steps per revolution [-]
phase_list = 0:5:175;  % azimuths theta [deg] of the CACTUS snapshots
pitch_list = -10:10:10;  % upper-blade pitch offsets beta [deg]
tsr = 4;  % tip-speed ratio lambda [-]
rev = 9; %We are taking the values from the 9th revolution. 

%% Loading the planes conducted in the experiments
% PIV plane positions X [mm] -> X/D = -0.267, -0.067, 0.067, 0.267, 0.433.
x_planes = [-400, -100, 100, 400, 650];    % This is in mm (which should be converted as and when required)
% Lateral positions y/R (unused for the contours).
yslice_list = -2:0.25:2;  %As a function of R


%% Currently only analysing pitch 0 and phase 0

% Lateral position Y/D of interest; only used to find y_slice, which is not used below.
y_d_required = 0.25;   %%This is the input value for the search

pitch_search  = find(pitch_list == 0);
phase_search = find(phase_list == 0);
y_slice = find(yslice_list == y_d_required*2);

%% Create the geometry render of the X-Rotor
tower_height = 1.5;
tower_diameter = 0.05;
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, 0, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

grid_size = 101;  % number of CACTUS field points per direction (unused below)
% tower_height, tower_diameter, rotor_diameter, strut_length, azimuth, airfoil, chord_upper, chord_lower, chord_mount, span_upper, span_lower, blade_pitch, cone_upper, cone_lower)

% Section 1: u/U_inf on the plane X, CACTUS (left) vs. PIV (right), viewed from downstream (view(90,0): camera on the +x axis looking upstream, +Y to the right).
%% Now plot the contour of X velocity at this slice
% 
for phase_search = 1:length(phase_list)
    for planes = 1:length(x_planes)
        VelocityContourSlices = figure(Renderer="opengl");

        %Load data from cactus
        file = sprintf('data_CACTUS_discrete/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
        load(file);
        
        tcl = tiledlayout(1,2, TileSpacing='tight');
        colormap(jet(11));
        
        %Numerical plots
        ax1 = nexttile(tcl);
        % CACTUS: total u/U_inf = induced U/U_inf + 1, sliced at x = X/D with nearest-neighbour interpolation.
        s_x = slice(CACTUS_3D.x/D, CACTUS_3D.y/D, CACTUS_3D.z/D, CACTUS_3D.U/U+1, x_planes(planes)/1000/D, [], [], "nearest");
        hold on
        daspect([1 1 1])
        s_x.EdgeAlpha = 0;
        clim([0.2, 1.1])
        % xlim([-0.75, 0.75])
        ylim([-0.75, 0.75])
        zlim([-0.75, 0.75])
        view(90,0)
        title('CACTUS')
        shading interp
          
        % Dashed outline of the projected frontal area of the rotor in the Y-Z plane (two trapezoids):
        % roots at Y/D = +-1/6 (r = 0.25 m), tips at Y/D = +-0.5, upper tip Z/D = 1*cos(30)/1.5, lower tip
        % Z/D = -0.65*cos(50)/1.5. Drawn at x = 100 so it lies in front of the plane in this view.
        plot3(100*[1, 1, 1, 1, 1, 1, 1], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.5)   
    
        %Experimental plots
        ax2 = nexttile(tcl);
        folder_exp = 'Experimental_data_DBensason/Stitched_flow_fields_share/';
        
        file_exp = sprintf('Phase_%g_x_%g.txt', phase_list(phase_search), x_planes(planes));
        exp = readmatrix(fullfile(folder_exp,file_exp));
        x_exp = exp(:,1);
        y_exp = exp(:,2);
        z_exp = exp(:,3);
        U_exp = exp(:,4);
        Vortx_exp = exp(:,7);
        % PIV planes are stored as 801 x 801 grids; coordinates in units of R (author-confirmed), divided by 2 below to give /D.
        xr = reshape(x_exp,[801 801]);
        yr = reshape(y_exp,[801 801]);
        zr = reshape(z_exp,[801 801]);
        Uxr = reshape(U_exp,[801 801]);
        Vortxr = reshape(Vortx_exp,[801 801]);
    
        surf(xr/2,yr/2,zr/2,Uxr,'EdgeColor','none')
        hold on
        title('Experiment')
        view(90,0)
        clim([0.2, 1.1])
        daspect([1 1 1])
        % xlim([-0.75, 0.75])
        ylim([-0.75, 0.75])
        zlim([-0.75, 0.75])
        shading interp
        plot3(100*[1, 1, 1, 1, 1, 1, 1], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.5)   
    
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.89;
        colorbarpos(2) = 0.2;
        %colorbarpos(4)=colorbarpos(4)*0.3;
        % ylabel(cbar,'$\overline{\omega}_x D/U_{\infty}$[-]', 'interpreter', 'latex', 'FontSize', 14)
        set(cbar,'Position',colorbarpos);
        clim([0.2, 1.1])
        title(tcl, sprintf('X/D = %1.2g, Azimuth = %g', x_planes(planes)/1000/D, phase_list(phase_search)))

        exportgraphics(VelocityContourSlices, sprintf('figures/vel_contour_x_d_%1.2g_theta_%g.png',x_planes(planes)/1000/D, phase_list(phase_search)), Resolution=300);
    end
end

% Section 2: streamwise vorticity omega_x*D/U_inf, CACTUS vs. PIV.
%% Now plot the contour of X vorticity at these locations
% 
for phase_search = 1:length(phase_list)
    for planes = 1:length(x_planes)
        VorticityContourSlices = figure(Renderer="opengl");
        
        tcl = tiledlayout(1,2, TileSpacing='tight');
        colormap(brewermap(51, '-RdBu'));
        
        %Numerical plots
        ax1 = nexttile(tcl);
        s_x = slice(CACTUS_3D(phase_search, pitch_search).x/D, CACTUS_3D(phase_search, pitch_search).y/D, CACTUS_3D(phase_search, pitch_search).z/D, CACTUS_3D(phase_search, pitch_search).vortx.*D/U, x_planes(planes)/1000/D, [], [], "nearest");
        hold on
        daspect([1 1 1])
        s_x.EdgeAlpha = 0;
        clim([-10, 10])
        % xlim([-0.75, 0.75])
        ylim([-0.75, 0.75])
        zlim([-0.75, 0.75])
        view(90,0)
        title('CACTUS')
        shading interp
          
        plot3(100*[1, 1, 1, 1, 1, 1, 1], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.5)   
    
        %Experimental plots
        ax2 = nexttile(tcl);
        folder_exp = 'Experimental_data_DBensason/Stitched_flow_fields_share/';
        
        file_exp = sprintf('Phase_%g_x_%g.txt', phase_list(phase_search), x_planes(planes));
        exp = readmatrix(fullfile(folder_exp,file_exp));
        x_exp = exp(:,1);
        y_exp = exp(:,2);
        z_exp = exp(:,3);
        U_exp = exp(:,4);
        Vortx_exp = exp(:,7);
        xr = reshape(x_exp,[801 801]);
        yr = reshape(y_exp,[801 801]);
        zr = reshape(z_exp,[801 801]);
        Uxr = reshape(U_exp,[801 801]);
        % PIV vorticity converted to dimensional omega_x [1/s] (the code assumes the file stores omega_x*c/U_inf), then *D/U_inf below.
        Vortxr = reshape(Vortx_exp,[801 801])*U/chord;
    
        surf(xr/2,yr/2,zr/2,Vortxr*D/U,'EdgeColor','none')
        hold on
        title('Experiment')
        view(90,0)
        clim([-10, 10])
        daspect([1 1 1])
        % xlim([-0.75, 0.75])
        ylim([-0.75, 0.75])
        zlim([-0.75, 0.75])
        shading interp
        plot3(100*[1, 1, 1, 1, 1, 1, 1], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.5)   
    
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.89;
        colorbarpos(2) = 0.2;
        %colorbarpos(4)=colorbarpos(4)*0.3;
        % ylabel(cbar,'$\overline{\omega}_x D/U_{\infty}$[-]', 'interpreter', 'latex', 'FontSize', 14)
        set(cbar,'Position',colorbarpos);
        clim([-10, 10])
        title(tcl, sprintf('X/D = %1.2g, Azimuth = %g', x_planes(planes)/1000/D, phase_list(phase_search)))

        exportgraphics(VorticityContourSlices, sprintf('figures/vort_contour_x_d_%1.2g_theta_%g.png',x_planes(planes)/1000/D, phase_list(phase_search)), Resolution=300);
    end
end



% Section 3: Q-criterion isosurface of the CACTUS field at theta = 175 deg, pitch 0.
%% Plot the Q-criterion

%For some unexplaianble reason, curl function likes the inputs in this
%order


pitch_search = find(pitch_list == 0);
phase_search = find(phase_list == 175);

%Load data from cactus
file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
load(file);

x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

% Q from the total normalised velocity (u/U_inf = U/U_inf + 1, v/U_inf, w/U_inf) with grid spacings
% 0.0248, 0.0198, 0.0149 (x, y, z; hard-coded, length unit not stated - with velocities /U_inf, Q is only
% non-dimensional if these are spacings /D); see computeQCriterion.m for the formula and caveats.
Q_criterion = computeQCriterion(CACTUS_3D.U/U + 1, CACTUS_3D.V/U, CACTUS_3D.W/U, 0.0248, 0.0198, 0.0149);

% %% Plot Q-criterion from CACTUS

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

p = patch(isosurface(CACTUS_3D.x/D, CACTUS_3D.y/D, CACTUS_3D.z/D, Q_criterion, 3));
set(p,'FaceColor',tud.cyan);  %Cyan
set(p,'FaceAlpha',0.35);
set(p,'EdgeColor','none');
hold on
v = [3.5 -5 2];
[caz,cel] = view(v);

camlight
lighting gouraud

zlim([-1, 1])
xlim([-0.5, 2])
ylim([-0.5, 0.5])
title(sprintf('Azimuth = %g', phase_list(phase_search)));




% Section 4: isosurfaces omega_i*D/U_inf = +5 (red) and -5 (blue) for i = x, y, z. Requires the
% isosurface structs Vort*_iso_positive/negative in the workspace (see header NOTE (c)).
%% Plot isosurfaces from CACTUS


IsoSurfaces = figure('renderer','OpenGL');

tcl = tiledlayout(1,3, TileSpacing='tight', Padding='tight');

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



ax3 = nexttile(tcl); %For the Z-vortices
surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k')

surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k')
surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k')

p = patch(Vortz_iso_positive);
    set(p,'FaceColor',tud.red);  %Red
    set(p,'FaceAlpha',0.55);
    set(p,'EdgeColor','none');
    hold on

p = patch(Vortz_iso_negative);
    set(p,'FaceColor',tud.blue);  %Red
    set(p,'FaceAlpha',0.55);
    set(p,'EdgeColor','none');
    hold on

v = [3.5 -5 2];
[caz,cel] = view(v);

camlight
lighting gouraud
title('$\omega_z D/U_{\infty}$', Interpreter='latex')
zlim([-1, 1])
xlim([-0.5, 2])
ylim([-0.5, 0.5])
title(tcl, sprintf('Azimuth = %g', phase_list(phase_search)));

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

% Section 5: animation over azimuth of the omega_x*D/U_inf = +-5 isosurfaces (one frame per phase).
%% Generate animation

% Obtaining the vorticity as well, to later get the vorticity isosurfaces

%For some unexplaianble reason, curl function likes the inputs in this
%order
% files = 0:73 %0:78; % 3 less than 29 to end at phase 0
% Create file for the animation
video_name = 'Isosurface_animation';
path_figures = 'figures_publication/';
myVideo = VideoWriter(fullfile(path_figures,video_name)); %open video file
myVideo.FrameRate = 10;  %can adjust this, 5 - 10 works well for me
myVideo.Quality = 100;
open(myVideo)


for i = 1:length(phase_list)
    pitch_search = find(pitch_list == 0);
    phase_search = i;
    
    %Load data from cactus
    file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    
    x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);
    
    %Get the isosurfaces of the vorticity in x
    % isosurface structs of omega_x*D/U_inf at +5 and -5.
    Vortx_iso_positive = isosurface(CACTUS_3D.x/D, CACTUS_3D.y/D, CACTUS_3D.z/D, CACTUS_3D.vortx*D/U, 5);
    Vortx_iso_negative = isosurface(CACTUS_3D.x/D, CACTUS_3D.y/D, CACTUS_3D.z/D, CACTUS_3D.vortx*D/U, -5);   
    
    IsoSurfaces = figure('renderer','OpenGL');
    
    tcl = tiledlayout(1,3, TileSpacing='tight', Padding='tight');
    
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
    xticklabels([])
    yticklabels([])
    zticklabels([])
    % Frames are grabbed from figure 1 at 1920 x 963 px; assumes the new figure is figure 1 (no other figures open).
    f = figure(1);
    f.Position = [1          41        1920         963];
    frame = getframe(gcf); %get frame
    writeVideo(myVideo, frame);
    % breaker
    close Figure 1
end

% Section 6: animation over azimuth of the Q-criterion isosurface Q = 0.5.
%% Generate animation - Q-criterion

% Obtaining the vorticity as well, to later get the vorticity isosurfaces

%For some unexplaianble reason, curl function likes the inputs in this
%order
% files = 0:73 %0:78; % 3 less than 29 to end at phase 0
% Create file for the animation
video_name = 'Q_criterion_animation_smallest';
path_figures = 'figures_publication/';
myVideo = VideoWriter(fullfile(path_figures,video_name)); %open video file
myVideo.FrameRate = 10;  %can adjust this, 5 - 10 works well for me
myVideo.Quality = 100;
open(myVideo)


for i = 1:length(phase_list)
    pitch_search = find(pitch_list == 0);
    phase_search = i;
    
    %Load data from cactus
    file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
    load(file);
    
    x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);
    
    Q_criterion = computeQCriterion(CACTUS_3D.U/U + 1, CACTUS_3D.V/U, CACTUS_3D.W/U, 0.0248, 0.0198, 0.0149);
    
    % %% Plot Q-criterion from CACTUS
    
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
    
    p = patch(isosurface(CACTUS_3D.x/D, CACTUS_3D.y/D, CACTUS_3D.z/D, Q_criterion, 0.5));
    set(p,'FaceColor',tud.cyan);  %Cyan
    set(p,'FaceAlpha',0.35);
    set(p,'EdgeColor','none');
    hold on
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    
    camlight
    lighting gouraud
    
    zlim([-1, 1])
    xlim([-0.5, 2])
    ylim([-0.5, 0.5])
    title(sprintf('Azimuth = %g', phase_list(phase_search)));
    xticklabels([])
    yticklabels([])
    zticklabels([])
    f = figure(1);
    f.Position = [1          41        1920         963];
    frame = getframe(gcf); %get frame
    writeVideo(myVideo, frame);
    % breaker
    close Figure 1
end
