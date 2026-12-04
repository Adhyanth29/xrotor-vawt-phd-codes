% =====================================================================================================
% plot_ALM_windfarm_single_turbine_tests.m
% PURPOSE: preliminary set-up checks for the wind-farm study of A. Giri Ajay, D. De Tavernier, 'Enhancing
% wake recovery in vertical-axis wind farms through blade pitching', J. Renewable Sustainable Energy 18,
% 033302 (2026) (JRSE 2026), using a SINGLE H-Rotor (D = 160 m, AR = 1, lambda = 4.5, no pitch offset).
% Compares the near wake on YZ planes X/D = 0..5 for different inflow / ground set-ups: ABL (log-law)
% vs uniform inflow, inlet TI 2 % vs 8 %, and different vertical placements of the rotor/ground in the
% mesh. Not a paper figure; on-screen figures only (nothing is saved). The title line below is
% inherited from the X vs H script.
%
% INPUTS (folder data_structures_farm_test/, created by create_data_structures_ALM_H_single_rotor_check.m
% from the cases in 'Windfarm cases/'), struct arrays indexed by plane i with location(i) = X/D = 0..5:
%   h_ti2_abl   : case Single_rotor_ABL_TI_2_ZD0     (ABL inlet, TI 2 %; titled 'ABL TI = 2% updated')
%   h_ti8_abl   : case Single_rotor_ABL_TI_8         (ABL inlet, TI 8 %; tiles commented out)
%   h_ti2       : case Single_rotor_no_ABL_TI_2      (uniform inflow, TI 2 %)
%   h_ti8       : case Single_rotor_no_ABL_TI_8      (uniform inflow, TI 8 %; tiles commented out)
%   h_ti2_z0    : case Single_rotor_no_ABL_TI_2_ZD0  (uniform inflow, TI 2 %)
%   h_ti2_zm0p7 : case Single_rotor_no_ABL_TI_2_ZD-0.7 (uniform inflow, TI 2 %)
%   The suffixes ZD0 / ZD-0.7 mean that the rotor is placed at Z/D = 0 and Z/D = -0.7 (author-confirmed); from the
%   rotor outlines drawn below, the rotor spans Z = 30..190 m in the ZD0 cases and Z/D = -0.5..0.5 (rotor centre at
%   Z = 0, ground at Z/D = -0.7 according to the tile titles) in the ZD-0.7 case.
%   Fields: uq, vq, wq = time-averaged u, v, w [m/s]; vortq = omega_x = dw/dy - dv/dz [1/s];
%   kq = modelled TKE k [m^2/s^2]; v_quiver, w_quiver = v, w on the coarse arrow grid.
%   yq_h, zq_h [m]: Y -1.5D..1.5D, Z 0..3D (step 0.005D). NOTE: ReadALM_H_farm_single_turbine.m keeps
%   only data with 0 < Z < 2.5D, so values above Z = 2.5D are extrapolated by scatteredInterpolant.
%   colour.mat, tud.mat (colour structs).
% FIGURE LAYOUT: rows = planes, columns = [ABL TI 2 % (ZD0) | uniform TI 2 % | uniform TI 2 % ZD-0.7 |
% uniform TI 2 % ZD0]. Lengths normalised by D, velocities by U_inf = 10 m/s.
% DEPENDENCIES: brewermap.m.
% HOW TO RUN: from this folder, section by section.
% =====================================================================================================
%% Code to plot the results of ALM for VAWT wakes X vs H - FULL SIZE ROTORS
clear all

%% Colour scheme
% Colour structs colour and tud (hex/RGB codes).
% Loading colour scheme
load colour
load tud
% Rest of the colours are loaded through brewermap.m

%% Loading the data set - true set
% Single-rotor test data (see file header for the case behind each struct) and grids [m].

load data_structures_farm_test/h_ti2
load data_structures_farm_test/h_ti2_abl
load data_structures_farm_test/h_ti8
load data_structures_farm_test/h_ti8_abl
load data_structures_farm_test/h_ti2_z0
load data_structures_farm_test/h_ti2_zm0p7
load data_structures_farm_test/y_quiver_h
load data_structures_farm_test/yq_h
load data_structures_farm_test/z_quiver_h
load data_structures_farm_test/zq_h

%% Variables
% Rotor geometry and operating point (same H-Rotor as in the farm study).
D = 160;  % rotor diameter D [m]
AR = 1;  % aspect ratio AR = H/D [-]
H = AR*D;  % blade span = rotor height H [m]
A = H*D;  % rotor frontal area A = H*D [m^2]
L = sqrt(A);  % momentum length scale sqrt(A) [m]
U = 10;  % reference velocity U_inf [m/s]
tsr = 4.5;   % tip-speed ratio lambda [-]

chord = 4;  % blade chord c [m]

location = 0:5;  % X/D of the sampled YZ planes (index i) [-]
pitch = -10:10:10;  % not used (single-rotor cases have no pitch index)

%% Calculating TI
% Turbulence intensity TI = sqrt(2/3 k) / U_inf as a fraction [-] (isotropic estimate from the
% modelled TKE, normalised by the reference velocity; plot_ALM_windfarm_ABL.m uses 100*sqrt(2k)/|U| (the definition of the paper figures)
% instead). Computed for four cases but not used in the plots below.
for i = 1:length(location)
    h_ti2_abl(i).TI = sqrt(2/3*h_ti2_abl(i).kq)./U;
    h_ti8_abl(i).TI = sqrt(2/3*h_ti8_abl(i).kq)./U;
    h_ti2(i).TI = sqrt(2/3*h_ti2(i).kq)./U;
    h_ti8(i).TI = sqrt(2/3*h_ti8(i).kq)./U;
end
%% Streamwise velocity contour plots - ABL
% -----------------------------------------------------------------------------------------------
% u/U_inf on the YZ planes X/D = 1, 3, 5 (rows) for the four set-ups (columns, see header).
% Dashed box: rotor projected area; arrows: in-plane (v, w)/U_inf (AutoScale off: drawn unscaled,
% the 0.5 scale argument should have no effect);
% black line: iso-line u/U_inf = 0.95.
% -----------------------------------------------------------------------------------------------

j = 2;  % not used (no pitch index in these structs)
spacing = [find(location == 1), find(location == 3), find(location == 5)];  % plane indices of X/D = 1, 3, 5

VelocityContour = figure('renderer','OpenGL');
colormap(jet(9))
tcl = tiledlayout(3, 4, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];  % not used (tiles are filled in order)
count = 0;
for i = spacing
    %TI2_ABL
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_abl(i).uq/U, 'edgealpha', 0);  % u/U_inf; Y/D from the rotor axis, Z/D as stored in the case
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)  % rotor projected area: Y/D = +-0.5, Z = 30..190 m
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_abl(i).v_quiver/U, h_ti2_abl(i).w_quiver/U, 10*zeros(size(h_ti2_abl(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_abl(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)  % wake boundary: iso-line u/U_inf = 0.95
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    ylabel(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
    title('ABL TI = 2% updated', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([0.3, 1.2])
    daspect([1 1 1])

    % %TI8_ABL
    % nexttile(tcl)
    % surf(yq_h/D, zq_h/D, h_ti8_abl(i).uq/U, 'edgealpha', 0);
    % xlim([-1.5, 1.5])
    % ylim([0, 2.5])
    % hold on
    % 
    % plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    % quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti8_abl(i).v_quiver/U, h_ti8_abl(i).w_quiver/U, 10*zeros(size(h_ti8_abl(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    % contour3(yq_h/D, zq_h/D, h_ti8_abl(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    % 
    % xticks([-1.5:0.5:1.5])
    % yticks([0:0.35:1.5])
    % title('ABL TI = 8%', 'interpreter', 'latex', 'fontsize', 14)
    % view(2)
    % caxis([0.3, 1.2])
    % daspect([1 1 1])


    %TI2_no_ABL
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2(i).uq/U, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2(i).v_quiver/U, h_ti2(i).w_quiver/U, 10*zeros(size(h_ti2(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    title('No ABL TI = 2%', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([0.3, 1.2])
    daspect([1 1 1])

    % %TI8_no_ABL
    % nexttile(tcl)
    % surf(yq_h/D, zq_h/D, h_ti8(i).uq/U, 'edgealpha', 0);
    % xlim([-1.5, 1.5])
    % ylim([0, 2.5])
    % hold on
    % 
    % plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    % quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti8(i).v_quiver/U, h_ti8(i).w_quiver/U, 10*zeros(size(h_ti8(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    % contour3(yq_h/D, zq_h/D, h_ti8(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    % 
    % xticks([-1.5:0.5:1.5])
    % yticks([0:0.35:1.5])
    % title('No ABL TI = 8%', 'interpreter', 'latex', 'fontsize', 14)
    % view(2)
    % caxis([0.3, 1.2])
    % daspect([1 1 1])
    % 
    %TI2_no_ABL_Z-0.7
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_zm0p7(i).uq/U, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on

    % Rotor outline at Z/D = -0.5..0.5 for the ZD-0.7 case; only its upper half lies within the
    % plotted range Z/D = 0..2.5.
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_zm0p7(i).v_quiver/U, h_ti2_zm0p7(i).w_quiver/U, 10*zeros(size(h_ti2_zm0p7(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_zm0p7(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    title('No ABL TI = 2% Ground Z/D = -0.7', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([0.3, 1.2])
    daspect([1 1 1])

    %TI2_no_ABL_Z0
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_z0(i).uq/U, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_z0(i).v_quiver/U, h_ti2_z0(i).w_quiver/U, 10*zeros(size(h_ti2_z0(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_z0(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    title('No ABL TI = 2% updated', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([0.3, 1.2])
    daspect([1 1 1])
end

xlabel(tcl, 'Y/D [-]')
ylabel(tcl, 'Z/D [-]')

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
% colorbarpos=cbar.Position;
cbar.Layout.Tile = 'east';
ylabel(cbar,'Streamwise velocity $U/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 14)
% set(cbar,'Position',colorbarpos);
caxis([0.3, 1.2])
% saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');


%% Streamwise vorticity contours - ABL
% -----------------------------------------------------------------------------------------------
% Normalised streamwise vorticity omega_x D/U_inf on X/D = 1, 3, 5 for the same four set-ups
% (colour range +-0.1).
% -----------------------------------------------------------------------------------------------
j = 2;
spacing = [find(location == 1), find(location == 3), find(location == 5)];  % plane indices of X/D = 1, 3, 5

VorticityContour = figure('renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))
tcl = tiledlayout(3, 4, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];
count = 0;


for i = spacing
    %TI2_ABL
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_abl(i).vortq/U*D, 'edgealpha', 0);  % omega_x*D/U_inf [-]
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_abl(i).v_quiver/U, h_ti2_abl(i).w_quiver/U, 10*zeros(size(h_ti2_abl(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_abl(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:2.5])
    ylabel(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
    title('ABL TI = 2% updated', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([-0.1, 0.1])
    daspect([1 1 1])

    % %TI8_ABL
    % nexttile(tcl)
    % surf(yq_h/D, zq_h/D, h_ti8_abl(i).vortq/U*D, 'edgealpha', 0);
    % xlim([-1.5, 1.5])
    % ylim([0, 2.5])
    % hold on
    % 
    % plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    % quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti8_abl(i).v_quiver/U, h_ti8_abl(i).w_quiver/U, 10*zeros(size(h_ti8_abl(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    % contour3(yq_h/D, zq_h/D, h_ti8_abl(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    % 
    % xticks([-1.5:0.5:1.5])
    % yticks([0:0.35:1.5])
    % title('ABL TI = 8%', 'interpreter', 'latex', 'fontsize', 14)
    % view(2)
    % caxis([-0.1, 0.1])
    % daspect([1 1 1])


    %TI2_no_ABL
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2(i).vortq/U*D, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2(i).v_quiver/U, h_ti2(i).w_quiver/U, 10*zeros(size(h_ti2(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:2.5])
    title('No ABL TI = 2%', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([-0.1, 0.1])
    daspect([1 1 1])

    % %TI8_no_ABL
    % nexttile(tcl)
    % surf(yq_h/D, zq_h/D, h_ti8(i).vortq/U*D, 'edgealpha', 0);
    % xlim([-1.5, 1.5])
    % ylim([0, 2.5])
    % hold on
    % 
    % plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    % quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti8(i).v_quiver/U, h_ti8(i).w_quiver/U, 10*zeros(size(h_ti8(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    % contour3(yq_h/D, zq_h/D, h_ti8(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    % 
    % xticks([-1.5:0.5:1.5])
    % yticks([0:0.35:1.5])
    % title('No ABL TI = 8%', 'interpreter', 'latex', 'fontsize', 14)
    % view(2)
    % caxis([-0.1, 0.1])
    % daspect([1 1 1])

    %TI2_no_ABL_Z-0.7
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_zm0p7(i).vortq/U*D, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on

    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_zm0p7(i).v_quiver/U, h_ti2_zm0p7(i).w_quiver/U, 10*zeros(size(h_ti2_zm0p7(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_zm0p7(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:2.5])
    % NOTE: the title says TI = 8 %, but the data plotted are the TI 2 % ZD-0.7 case (h_ti2_zm0p7).
    title('No ABL TI = 8% Ground Z/D = -0.7', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([-0.1, 0.1])
    daspect([1 1 1])

    %TI2_no_ABL_Z0
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_z0(i).vortq/U*D, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_z0(i).v_quiver/U, h_ti2_z0(i).w_quiver/U, 10*zeros(size(h_ti2_z0(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_z0(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:2.5])
    title('No ABL TI = 2% updated', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([-0.1, 0.1])
    daspect([1 1 1])
end

xlabel(tcl, 'Y/D [-]')
ylabel(tcl, 'Z/D [-]')

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
% colorbarpos=cbar.Position;
cbar.Layout.Tile = 'east';
ylabel(cbar,'Vorticity[-]', 'interpreter', 'latex', 'FontSize', 14)
% set(cbar,'Position',colorbarpos);
caxis([-0.1, 0.1])
% saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');


%% Turbulent Kinetic Energy
% -----------------------------------------------------------------------------------------------
% Modelled turbulent kinetic energy k [m^2/s^2] (not normalised, although the colour-bar label
% reads [-]) on X/D = 0, 3, 5 for the same four set-ups.
% -----------------------------------------------------------------------------------------------

j = 2;
spacing = [find(location == 0), find(location == 3), find(location == 5)];  % plane indices of X/D = 0, 3, 5

VelocityContour = figure('renderer','OpenGL');
colormap(jet(9))
tcl = tiledlayout(3, 4, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];
count = 0;
for i = spacing
    %TI2_ABL
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_abl(i).kq, 'edgealpha', 0);  % modelled TKE k [m^2/s^2]
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_abl(i).v_quiver/U, h_ti2_abl(i).w_quiver/U, 10*zeros(size(h_ti2_abl(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_abl(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    ylabel(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
    title('ABL TI = 2% updated', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([0, 4])
    daspect([1 1 1])

    % %TI8_ABL
    % nexttile(tcl)
    % surf(yq_h/D, zq_h/D, h_ti8_abl(i).kq, 'edgealpha', 0);
    % xlim([-1.5, 1.5])
    % ylim([0, 2.5])
    % hold on
    % 
    % plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    % quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti8_abl(i).v_quiver/U, h_ti8_abl(i).w_quiver/U, 10*zeros(size(h_ti8_abl(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    % contour3(yq_h/D, zq_h/D, h_ti8_abl(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    % 
    % xticks([-1.5:0.5:1.5])
    % yticks([0:0.35:1.5])
    % title('ABL TI = 8%', 'interpreter', 'latex', 'fontsize', 14)
    % view(2)
    % caxis([0, 4])
    % daspect([1 1 1])


    %TI2_no_ABL
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2(i).kq, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2(i).v_quiver/U, h_ti2(i).w_quiver/U, 10*zeros(size(h_ti2(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    title('No ABL TI = 2%', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([0, 4])
    daspect([1 1 1])

    % %TI8_no_ABL
    % nexttile(tcl)
    % surf(yq_h/D, zq_h/D, h_ti8(i).kq, 'edgealpha', 0);
    % xlim([-1.5, 1.5])
    % ylim([0, 2.5])
    % hold on
    % 
    % plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    % quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti8(i).v_quiver/U, h_ti8(i).w_quiver/U, 10*zeros(size(h_ti8(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    % contour3(yq_h/D, zq_h/D, h_ti8(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    % 
    % xticks([-1.5:0.5:1.5])
    % yticks([0:0.35:1.5])
    % title('No ABL TI = 8%', 'interpreter', 'latex', 'fontsize', 14)
    % view(2)
    % caxis([0, 4])
    % daspect([1 1 1])


    %TI2_no_ABL_Z-0.7
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_zm0p7(i).kq, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on

    % Rotor outline at Z/D = -0.5..0.5 for the ZD-0.7 case (see above).
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_zm0p7(i).v_quiver/U, h_ti2_zm0p7(i).w_quiver/U, 10*zeros(size(h_ti2_zm0p7(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_zm0p7(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:2.5])
    title('No ABL TI = 2% Ground Z/D = -0.7', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([0, 4])
    daspect([1 1 1])

    %TI2_no_ABL_Z0
    nexttile(tcl)
    surf(yq_h/D, zq_h/D, h_ti2_z0(i).kq, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h_ti2_z0(i).v_quiver/U, h_ti2_z0(i).w_quiver/U, 10*zeros(size(h_ti2_z0(i).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h/D, zq_h/D, h_ti2_z0(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    title('No ABL TI = 2% updated', 'interpreter', 'latex', 'fontsize', 14)
    view(2)
     caxis([0, 4])
    daspect([1 1 1])
end

xlabel(tcl, 'Y/D [-]')
ylabel(tcl, 'Z/D [-]')

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
% colorbarpos=cbar.Position;
cbar.Layout.Tile = 'east';
ylabel(cbar,'TKE $k$ [-]', 'interpreter', 'latex', 'FontSize', 14)
% set(cbar,'Position',colorbarpos);
caxis([0, 4])