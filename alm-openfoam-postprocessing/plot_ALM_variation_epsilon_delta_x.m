% plot_ALM_variation_epsilon_delta_x.m - wake sensitivity of the full-scale H-Rotor ALM to the projection width
% ratio eps/Delta_grid: 2 x 4 panel of streamwise velocity contours u/U_inf on cross-stream (Y-Z) planes
% for eps/Delta_grid = 2, 2.5, 3, 4 (columns) at two downstream planes (rows), zero pitch. Not linked to a publication
% (internal analysis; the section title says 'for poster'). Possibly related to the
% eps/Delta_grid tuning on the blade loads in Phys. Fluids 36, 127161 (2024), Appendix A (same case folders as
% plot_ALM_CACTUS_rotor_performance.m); not confirmed, the paper shows no such wake contours.
% Inputs : data_structures_test/h_eps2.mat, h_eps2p5.mat, h_eps3.mat, h_eps4.mat (struct arrays h_eps*(i,j),
%          i = plane index into location = 0:10, j = 1 the single pitch case 0 deg), and the interpolation grids
%          yq_h, zq_h, y_quiver_h, z_quiver_h [m], all written by create_data_structures_H_rotor_eps_variation.m
%          (cases H_rotor_full/P0_full_mesh_control_attempt7_eps*, labelled 'D/20' in the original comments
%          of plot_ALM_CACTUS_rotor_performance.m; the author recalls the grid as likely D/40); colour.mat.
%          Fields used: uq (u on yq/zq grid) and v_quiver, w_quiver (v, w on the coarse vector grid) [m/s].
% Output : figure only; the exportgraphics call at the end is commented out.
% NOTE: the source csv files of these planes are named ..._xL_<n>.csv (n = X/L, L = sqrt(A)), while the panel
% labels below print 'X/D = n'; the planes are therefore probably at X/L = 1 and 3 (not confirmed).
% NOTE: two load lines use a Windows backslash path separator.
clear all


load data_structures_test/h_eps2.mat
load data_structures_test/h_eps2p5.mat
load data_structures_test/h_eps3.mat
load data_structures_test/h_eps4.mat
load data_structures_test/yq_h.mat
load data_structures_test/zq_h.mat
load data_structures_test\y_quiver_h.mat
load data_structures_test\z_quiver_h.mat

load colour.mat

%%
% Constants of the full-scale H-Rotor / X-Rotor comparison (Phys. Fluids 2024, Table I).
D_h = 122.55;  % H-Rotor diameter [m]
H_h = 105.02;  % H-Rotor height (blade span) [m]
U = 12;  % freestream velocity [m/s]
chord_x = 7.5;  % X-Rotor chord (not used here) [m]
chord_h = 4.61;  % H-Rotor chord [m] (not used here)
A = 12870;  % Common for both rotors
AR = 0.857;  % H-Rotor aspect ratio H/D [-]
L = sqrt(A);  % momentum length scale L = sqrt(A) [m] (not used here)
location = 0:10;  % plane indices stored in the data structures (0..10)
pitch = -10:10:10;  % pitch offsets of the main study [deg]; only j = 1 exists in these structures
%% Streamwise velocity for poster - HRotor
% Each tile: u/U_inf contour (jet, 9 levels, 0.2-1.2) on the Y/D-Z/D plane viewed from the top, dashed black
% rectangle = H-Rotor frontal area (|Y| <= D/2, |Z| <= H/2 = AR*D/2), grey arrows = in-plane velocity
% (v, w)/U_inf (scale 1.25), black line = u/U_inf = 0.95 iso-contour (wake edge). Lines/arrows are lifted to
% z = 10 so they show above the surface in view(2).
VelocityContour = figure('renderer', 'OpenGL');
tcl = tiledlayout(2,4, 'TileSpacing', 'tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
a = 9;  % number of colour levels
cmp = jet(a);
colormap(cmp)

u_cutoff = 0.95;  % wake-edge threshold u/U_inf (the contour level is hard-coded as 0.95 below)

%Location X/D = 1
% Row 1: plane location(i) = 1, pitch case j = 1 (0 deg); columns eps/Delta_grid = 2, 2.5, 3, 4.
i = find(location == 1);
j = 1;

nexttile(tcl)
        surf(yq_h/D_h, zq_h/D_h, h_eps2(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h_eps2(i,j).v_quiver/U, h_eps2(i,j).w_quiver/U, 10*zeros(length(h_eps2(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h_eps2(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        ylabel(sprintf('X/D = %g',location(i)))
        title('eps/delta = 2')

nexttile(tcl)
        surf(yq_h/D_h, zq_h/D_h, h_eps2p5(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h_eps2p5(i,j).v_quiver/U, h_eps2p5(i,j).w_quiver/U, 10*zeros(length(h_eps2p5(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h_eps2p5(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        title('eps/delta = 2.5')


nexttile(tcl)
 surf(yq_h/D_h, zq_h/D_h, h_eps3(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h_eps3(i,j).v_quiver/U, h_eps3(i,j).w_quiver/U, 10*zeros(length(h_eps3(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h_eps3(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        title('eps/delta = 3')

nexttile(tcl)
        surf(yq_h/D_h, zq_h/D_h, h_eps4(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h_eps4(i,j).v_quiver/U, h_eps4(i,j).w_quiver/U, 10*zeros(length(h_eps4(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h_eps4(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        title('eps/delta = 4')


%Location X/D = 3
% Row 2: plane location(i) = 3; same column order. The last tile also places the shared colour bar.
i = find(location == 3);
j = 1;

nexttile(tcl)
        surf(yq_h/D_h, zq_h/D_h, h_eps2(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h_eps2(i,j).v_quiver/U, h_eps2(i,j).w_quiver/U, 10*zeros(length(h_eps2(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h_eps2(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        ylabel(sprintf('X/D = %g',location(i)))
        title('eps/delta = 2')

nexttile(tcl)
        surf(yq_h/D_h, zq_h/D_h, h_eps2p5(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h_eps2p5(i,j).v_quiver/U, h_eps2p5(i,j).w_quiver/U, 10*zeros(length(h_eps2p5(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h_eps2p5(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        title('eps/delta = 2.5')


nexttile(tcl)
 surf(yq_h/D_h, zq_h/D_h, h_eps3(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h_eps3(i,j).v_quiver/U, h_eps3(i,j).w_quiver/U, 10*zeros(length(h_eps3(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h_eps3(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        title('eps/delta = 3')

nexttile(tcl)
        surf(yq_h/D_h, zq_h/D_h, h_eps4(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h_eps4(i,j).v_quiver/U, h_eps4(i,j).w_quiver/U, 10*zeros(length(h_eps4(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h_eps4(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        cx = caxis;
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.89;  % manual colour-bar placement (normalised figure units)
        colorbarpos(2) = 0.14;
        cbar.Label.VerticalAlignment = 'baseline';
        cbar.Label.Position = [0.1 1.22];
        cbar.Label.Rotation = 0;
        ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 20)
        set(cbar,'Position',colorbarpos);
        caxis([0.2, 1.2])
        title('eps/delta = 4')
daspect([1 1 1])
% xlabel(tcl, 'Y/D', 'FontSize', 12, 'interpreter', 'latex');
% ylabel(tcl, 'Z/D', 'FontSize', 12, 'interpreter', 'latex');

% exportgraphics(VelocityContour, sprintf('figures_poster/xrotor_vel_contour_xd_%g_colourbar.png',location(i)), 'Resolution', 1200);
