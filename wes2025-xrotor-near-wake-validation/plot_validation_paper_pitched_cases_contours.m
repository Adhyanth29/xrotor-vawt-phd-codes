% plot_validation_paper_pitched_cases_contours.m
%
% Plotting script for the PITCHED cases of A. Giri Ajay, D. Bensason, D. De Tavernier, "Validation of the near
% wake of a scaled X-Rotor vertical-axis wind turbine predicted by a free-wake vortex model", Wind Energ. Sci. 10,
% 1829-1847 (2025), Sect. 4.2. Compares CACTUS with the stereo-PIV of Bensason et al. (2024, Wind Energy) for fixed
% pitch offsets beta = -10, 0, +10 deg applied to the UPPER blades only (lower blades unpitched), at azimuth
% theta = 0 deg only, on wake planes X/D = 0.5, 0.7, 1.0, 1.4, 1.6. Positive beta = leading edge towards the
% rotation axis.
%
% Sections and figures (PDFs to figures_publication/):
%   * Isometric u/U_inf contours, CACTUS (top) vs PIV (bottom), one PDF per beta
%     -> Fig. 9  (isometric_vel_contour_pitch_<beta>_updated.pdf)
%   * Isometric omega_x*D/U_inf contours, CACTUS vs PIV, one PDF per beta
%     -> Fig. 10 (isometric_vort_contour_pitch_<beta>_updated.pdf)
%   * Test section (not in the paper): CACTUS u/U_inf on cross-flow planes X/D = 0.4:0.1:1 for the three pitch
%     cases side by side, PNGs to figures/. See the NOTE there: it needs a struct array CACTUS_3D(phase, pitch)
%     that this script does not create.
%
% Coordinates: origin at the cross-beam centre, X downstream, Y lateral (Y > 0 windward), Z up; all lengths / D.
%
% Inputs (relative to the working folder):
%   colour.mat, tud.mat  - colour structs.
%   data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_0_pitch_<beta>.mat
%       - CACTUS volume (struct CACTUS_3D: meshgrid x, y, z [m]; induced velocity U, V, W [m/s]; vorticity
%         vortx, vorty, vortz [1/s]), final setup with LB dynamic stall, 72 steps/rev, 9th revolution.
%   Experimental_data_DBensason/stitched_flow_pitched/stitched_flow/Pitch_<beta>_x_<x in mm>.mat
%       - struct concat_data with stitched PIV planes: x, y, z (plotted divided by 2 on X/D axes, i.e. stored
%         in units of R), Ux (plotted directly as u/U_inf) and vortx (multiplied by D/U only, i.e. treated as
%         dimensional omega_x in 1/s - unlike the beta = 0 text files of plot_validation_paper_contours.m).
% Dependencies: create_XROTOR_3D.m, brewermap.m (File Exchange).
% Run section by section from the folder containing the data folders.
%% Script to do the plots for the case with the pitch offsets

clear all

%% Load the colour stuff

load colour.mat
load tud.mat

%% Load constants
% Operating point of the scaled X-Rotor (WES 2025, Table 1).
D = 1.5;  % rotor diameter at the blade tips [m]
U = 4;  % freestream velocity U_inf [m/s]
chord = 0.075;  % blade chord c [m]
time_step = 72;  % CACTUS time steps per revolution (not used in this script)
phase_list = 0;   %% The pitched cases were only done for 1 phase
pitch_list = -10:10:10;  % fixed pitch offsets beta of the upper blades [deg]
tsr = 4;  % tip-speed ratio lambda at the blade tips [-]
phase_search = find(phase_list == 0);  % index of theta = 0 in phase_list (= 1)

%% Loading the planes conducted in the experiments
% Wake planes of the pitched PIV campaign: x_planes/1000/D = X/D = 0.5, 0.7, 1.0, 1.4, 1.6.
x_planes = [750, 1050, 1500, 2100, 2400];    % This is in mm (which should be converted as and when required)
% lateral slice positions y/R (not used in this script)
yslice_list = -1:0.25:1;  %As a function of R


%% Create the geometry render of the X-Rotor
tower_height = 1.5;  % tower height for the rotor rendering [m]
tower_diameter = 0.05;  % tower diameter for the rotor rendering [m]
% 3-D rotor geometry struct (tower, strut, blades); not drawn in the active sections.
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, 0, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);


%% Path for figures
path_figures = 'figures_publication/';

%% Now plot the contour of X velocity at this plane
% Fig. 9 of WES 2025: u/U_inf on X/D = 0.5, 0.7, 1, 1.4, 1.6 at theta = 0, CACTUS (top) vs PIV (bottom),
% one figure per pitch offset beta = -10, 0, 10 deg. X axis stretched (daspect 0.2) for visibility.
% 
for pitch_search = 1:length(pitch_list)
    IsometricVelocityContour = figure('position', [50, 100, 600, 400], 'renderer','OpenGL');
    tcl = tiledlayout(2,1,'tilespacing','none', Padding='tight');
    
    x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.0075,0.0075], [0.0075,0.0075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);
    
    %CACTUS
    ax1 = nexttile(tcl);
    hold on               

    for planes = 1:length(x_planes)
        % CACTUS volume for theta = 0 and this beta. NOTE: re-loaded for every plane (independent of the plane).
        file = sprintf('data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_3D_azimuth_%g_pitch_%g.mat',phase_list(phase_search), pitch_list(pitch_search));
        load(file);
        cactus = CACTUS_3D;
        clear CACTUS_3D
        norm_vel = cactus.U/U+1;  % Adding 1 to give us the streamwise velocity from induced velocity
        s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vel, x_planes(planes)/1000/D, [], [], "nearest");  % slice of u/U_inf at X = x_plane (nearest grid point)

        hold on
        v = [3.5 -5 2];
        [caz,cel] = view(v);
        hold on
        s_x.EdgeAlpha = 0;
        
        % Dashed outline of the rotor's projected frontal area on the plane X = const (units of D): Y/D from the
        % root radius 1/6 to the tip radius 0.5; Z/D = 1*cos(30 deg)/1.5 at the upper tips and
        % -0.65*cos(50 deg)/1.5 at the lower tips (upper/lower blade spans 1 m and 0.65 m, roots at Z = 0).
        plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
            x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
            [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
        % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
        % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    end
        
    grid off
    box on
    daspect([0.2 1 1])
    zlabel('Z/D [-]', interpreter = 'latex')
    clim([0.2, 1.1])
    xlim([0.45, 1.65])
    ylim([-0.75,0.75])
    zlim([-0.5,0.75])
    xticks([0.5, 0.7, 1.0, 1.4, 1.6])
    yticks([-1:0.5:1])
    zticks([-1:0.5:1])
    xticklabels("")
    yticklabels("")
    txt = 'CACTUS';
    text(1.4, 0, 1.25, txt, Rotation=-15);


    % --- Bottom tile: stereo-PIV (Bensason et al. 2024) for this beta ---
    %Experimental plots
    ax2 = nexttile(tcl);
    % Read the corresponding file of the experiments -- 0 azimuth only
    folder_exp = 'Experimental_data_DBensason/stitched_flow_pitched/stitched_flow/';
    for planes = 1:length(x_planes)
        % Loads struct concat_data for this beta and plane (x in mm in the file name).
        load(sprintf(append(folder_exp,'Pitch_%g_x_%g.mat'),pitch_list(pitch_search), x_planes(planes)));
          
        surf(concat_data.x/2,concat_data.y/2,concat_data.z/2,concat_data.Ux,'EdgeColor','none')  % coordinates /2 (units of R -> units of D); colour = u/U_inf
        hold on
        hold on

        plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25) 
    
    end
    grid off
    box on
    txt = 'Exp';
    text(1.4, 0, 1.25, txt, Rotation=-15);
    xlabel('X/D [-]', interpreter = 'latex', FontSize=11)
    label_h = ylabel('Y/D [-]', interpreter = 'latex', FontSize=11);
    label_h.Position(1) = 1.7; % change horizontal position of ylabel
    label_h.Position(2) = 0; % change vertical position of ylabel
    label_h.Position(3) = -0.65;
    zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
    daspect([0.2 1 1])
    xlim([0.45, 1.65])
    ylim([-0.75,0.75])
    zlim([-0.5,0.75])
    xticks([0.5, 0.7, 1.0, 1.4, 1.6])
    yticks([-1:0.5:1])
    zticks([-1:0.5:1])
    xticklabels([0.5, 0.7, 1.0, 1.4, 1.6])
    clim([0.2, 1.1])
    %setting view
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    % shading interp
    
    % 11-level discrete jet colormap for u/U_inf in [0.2, 1.1].
    a = 11;
    cmp = jet(a);
    colormap(cmp)

    % Colour bar only on the last pitch case (the PDFs are assembled side by side).
    if pitch_search == length(pitch_list)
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
    exportgraphics(IsometricVelocityContour, sprintf(append(path_figures,'isometric_vel_contour_pitch_%g_updated.pdf'),pitch_list(pitch_search)), 'Resolution', 600);
end

%% Isometric plots - vorticity contours
% Fig. 10 of WES 2025: streamwise vorticity omega_x*D/U_inf on the same planes, CACTUS (top) vs PIV (bottom),
% one figure per beta. |omega_x*D/U_inf| < 0.05 is blanked in CACTUS; colour range [-10, 10].

for pitch_search = 1:length(pitch_list)

    IsometricVorticityContour = figure('position', [50, 100, 600, 400]);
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
        % Normalised CACTUS streamwise vorticity omega_x*D/U_inf [-] (the end-of-line comment is copied from the
        % velocity section; nothing is added).
        norm_vort = cactus.vortx*D/U;  % Adding 1 to give us the streamwise velocity from induced velocity
        norm_vort(norm_vort<0.05 & norm_vort>-0.05) = nan;  % blank near-zero vorticity
        s_x = slice(cactus.x/D, cactus.y/D, cactus.z/D, norm_vort, x_planes(planes)/1000/D, [], [], "nearest");
    
        hold on
        v = [3.5 -5 2];
        [caz,cel] = view(v);
        hold on
        s_x.EdgeAlpha = 0;
        shading interp
        
        
        plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
            x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
            [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
        % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
        % contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    end

    grid off
    box on
    daspect([0.27 1 1])
    zlabel('Z/D [-]', interpreter = 'latex')
    clim([-10, 10])
    xlim([0.45, 1.65])
    ylim([-0.75,0.75])
    zlim([-0.5,0.75])
    xticks([0.5, 0.7, 1.0, 1.4, 1.6])
    yticks([-1:0.5:1])
    zticks([-1:0.5:1])
    xticklabels("")
    yticklabels("")
    txt = 'CACTUS';
    text(1.4, 0, 1.25, txt, Rotation=-15);


    %Experimental plots
    ax2 = nexttile(tcl);
    % Read the corresponding file of the experiments -- 0 azimuth only
    folder_exp = 'Experimental_data_DBensason/stitched_flow_pitched/stitched_flow/';
    for planes = 1:length(x_planes)
        load(sprintf(append(folder_exp,'Pitch_%g_x_%g.mat'),pitch_list(pitch_search), x_planes(planes)));
    
        surf(concat_data.x/2,concat_data.y/2,concat_data.z/2,concat_data.vortx*D/U,'EdgeColor','none')  % PIV vortx times D/U_inf, i.e. vortx is treated as dimensional omega_x [1/s] (not verified against the data files)
        hold on
        plot3([x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, x_planes(planes)/1000/D, ...
        x_planes(planes)/1000/D, x_planes(planes)/1000/D], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], ...
        [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25) 
    end
    
    grid off
    box on
    txt = 'Exp';
    text(1.4, 0, 1.25, txt, Rotation=-15);
    xlabel('X/D [-]', interpreter = 'latex', FontSize=11)
    label_h = ylabel('Y/D [-]', interpreter = 'latex', FontSize=11);
    label_h.Position(1) = 1.7; % change horizontal position of ylabel
    label_h.Position(2) = 0; % change vertical position of ylabel
    label_h.Position(3) = -0.65;
    zlabel('Z/D [-]', interpreter = 'latex', FontSize=11)
    daspect([0.27 1 1])
    xlim([0.45, 1.65])
    ylim([-0.75,0.75])
    zlim([-0.5,0.75])
    xticks([0.5, 0.7, 1.0, 1.4, 1.6])
    yticks([-1:0.5:1])
    zticks([-1:0.5:1])
    xticklabels([0.5, 0.7, 1.0, 1.4, 1.6])
    clim([-10, 10])
    %setting view
    v = [3.5 -5 2];
    [caz,cel] = view(v);
    % shading interp
    
    % Diverging red-blue colormap (31 levels), red = positive omega_x.
    colormap(brewermap(31, '-RdBu'));
    
    if pitch_search == length(pitch_list)
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.89;
        colorbarpos(2) = 0.275;
        cbar.Ticks = [-10:2.5:10];
        ylabel(cbar,'$\omega_x D/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 12)
        set(cbar,'Position',colorbarpos);
        clim([-10, 10])
    end
    
    set(ax1,'TickLabelInterpreter', 'latex', fontsize = 9)
    set(ax2,'TickLabelInterpreter', 'latex', fontsize = 9)
    
    exportgraphics(IsometricVorticityContour, sprintf(append(path_figures,'isometric_vort_contour_pitch_%g_updated.pdf'),pitch_list(pitch_search)), 'Resolution', 600);
end


%% Testing the velocity plots from CACTUS for a lot of X/D location to understand the discrepancy between the experiments and itself
% Not used in the paper: diagnostic CACTUS-only u/U_inf contours on cross-flow planes X/D = 0.4:0.1:1 for
% beta = -10, 0, 10 deg side by side (view along X), to find where CACTUS and PIV start to differ.
% NOTE: this section indexes CACTUS_3D(phase_search, pitch_search) as an M x N struct array (phases x pitch),
% an older data layout. The sections above clear CACTUS_3D after each load, so this section only runs if
% such a struct array is loaded into the workspace first. Output goes to figures/ (PNG), not figures_publication/.

% streamwise plane positions X/D [-]
x_test = 0.4:0.1:1;  %Normalised with diameter

for planes = 1:length(x_test)
    VelocityContourSlices = figure(Renderer="opengl");
    
    tcl = tiledlayout(1,3, TileSpacing='tight');
    colormap(jet(11));
    

    %Pitch -10
    
    ax1 = nexttile(tcl);
    pitch_search = find(pitch_list == -10);
    % u/U_inf = U/U_inf + 1 on the plane X/D = x_test(planes), beta = -10 deg.
    s_x = slice(CACTUS_3D(phase_search, pitch_search).x/D, CACTUS_3D(phase_search, pitch_search).y/D, CACTUS_3D(phase_search, pitch_search).z/D, CACTUS_3D(phase_search, pitch_search).U/U+1, x_test(planes), [], [], "nearest");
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
      
    % Projected frontal-area outline drawn at X = 100 (in front of the slice in the view along X) so it is
    % always visible.
    plot3(100*[1, 1, 1, 1, 1, 1, 1], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.5)   


    %Pitch 0
    
    ax2 = nexttile(tcl);
    pitch_search = find(pitch_list == 0);
    s_x = slice(CACTUS_3D(phase_search, pitch_search).x/D, CACTUS_3D(phase_search, pitch_search).y/D, CACTUS_3D(phase_search, pitch_search).z/D, CACTUS_3D(phase_search, pitch_search).U/U+1, x_test(planes), [], [], "nearest");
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
      
    plot3(100*[1, 1, 1, 1, 1, 1, 1], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6], [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.5)   

    %Pitch 10
    
    ax3 = nexttile(tcl);
    pitch_search = find(pitch_list == 10);
    s_x = slice(CACTUS_3D(phase_search, pitch_search).x/D, CACTUS_3D(phase_search, pitch_search).y/D, CACTUS_3D(phase_search, pitch_search).z/D, CACTUS_3D(phase_search, pitch_search).U/U+1, x_test(planes), [], [], "nearest");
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
    title(tcl, sprintf('X/D = %1.2g', x_test(planes)))

    exportgraphics(VelocityContourSlices, sprintf('figures/test_contour_x_d_%1.2g.png',x_test(planes)), Resolution=300);
end

%% test horizontal slices
% Empty placeholder section.
