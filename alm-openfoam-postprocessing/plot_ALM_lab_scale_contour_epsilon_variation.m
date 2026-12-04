% plot_ALM_lab_scale_contour_epsilon_variation.m - lab-scale (0.6 m) X-Rotor ALM validation: 1 x 4 panel of
% streamwise velocity u/U_inf on the cross-stream plane X/D = 1 for (1) the experiment, (2) ALM eps/Delta_grid = 2,
% (3) ALM eps/Delta_grid = 2 with dynamic stall, (4) ALM eps/Delta_grid = 2 with dynamic stall and flow-curvature
% correction; zero pitch. Not linked to a publication (exploratory / internal analysis of the lab-scale ALM cases).
% A final section plots the geometric angle of attack vs azimuth as a quick check.
% Inputs : data_structures_lab_scale_test/x_eps*.mat (struct arrays x_*(i,j), i = plane index into location = 0:10
%          (files ..._xD_<n>.csv, i.e. X/D = n), j = 1 = pitch 0) and the grids yq_x, zq_x, y_quiver_x, z_quiver_x [m],
%          all written by create_data_structure_X_rotor_lab_scale_eps_variation.m (cases X_rotor_small/XRotor_pitch0_eps*:
%          DS = dynamic stall, NDS = no dynamic stall, FC/NFC = with/without flow-curvature correction);
%          data_structures_lab_scale_test/Pitch_0_plane_<n>D.mat with struct 'stitched_data' (fields y, z = coordinates
%          presumably already normalised by D, as they are plotted directly; Ux [m/s]) holding the measured plane; colour.mat.
% Output : figures only; the exportgraphics call is commented out.
% NOTE: x_eps1, x_eps2_sheldahl and x_eps2_ds_mod are loaded but not plotted. Two load lines use backslash paths.
% NOTE: x_eps2.mat is also written, under the same name, by create_data_structure_X_rotor_lab_scale.m (pitch sweep
% of the DS_NFC_Re3e4 cases, columns j = -10/0/+10 deg). If that version is on disk, x_eps2(i,1) plotted as
% 'eps/delta = 2' is the pitch -10 deg dynamic-stall case, not the pitch-0 baseline.
% Operating chord Reynolds number is about 3e4 (lambda 5.55, U 2.7 m/s, c 0.03 m); 'Re8e4' in the source file names
% is a label only.
clear all


load data_structures_lab_scale_test/x_eps1.mat
load data_structures_lab_scale_test/x_eps2.mat
load data_structures_lab_scale_test/x_eps2_ds.mat
load data_structures_lab_scale_test/x_eps2_sheldahl.mat
load data_structures_lab_scale_test/x_eps2_ds_mod.mat
load data_structures_lab_scale_test/x_eps2_ds_fc.mat
% load data_structures_lab_scale_test/x_eps3.mat
% load data_structures_lab_scale_test/x_eps4.mat
% load data_structures_lab_scale_test/x_eps5.mat
load data_structures_lab_scale_test/yq_x.mat
load data_structures_lab_scale_test/zq_x.mat
load data_structures_lab_scale_test\y_quiver_x.mat
load data_structures_lab_scale_test\z_quiver_x.mat

% load data_structures_lab_scale_test/Pitch_0_plane_1D.mat


load colour.mat

%%
% Lab-scale X-Rotor constants.
D_x = 0.6;  % tip diameter [m]
AR = 0.857;  % aspect ratio H/D [-]
H_x = D_x*AR;  % rotor height [m]
U = 2.7;  % freestream velocity [m/s]
chord_x = 0.03;  % chord [m] (not used here)
A = 0.0612 + 0.13;   % frontal area [m^2]: lower + upper trapezoid (not used here)
location = 0:10;  % plane indices X/D = 0..10 stored in the data structures
pitch = 0;  % pitch offset [deg]
%% Streamwise velocity for poster - XRotor
% Each tile: u/U_inf contour (jet, 9 levels, 0.2-1.2) on the Y/D-Z/D plane viewed from the top; dashed black
% polygon = X-Rotor frontal outline drawn with full-scale proportions normalised by D (root half-width
% 25/150 = 1/6, upper blade 100/150 at 30 deg cone, lower blade 65/150 at 50 deg cone; Z = 0 at the root);
% grey arrows = in-plane velocity (v, w)/U_inf (ALM tiles only, scale 1.25); black line = u/U_inf = 0.95
% iso-contour (wake edge). Lines/arrows are lifted to z = 10 so they show above the surface in view(2).
VelocityContour = figure('position', [100, 100, 1200, 400], 'renderer', 'OpenGL');
tcl = tiledlayout(1,4, 'TileSpacing', 'tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
a = 9;  % number of colour levels
cmp = jet(a);
colormap(cmp)

u_cutoff = 0.95;  % wake-edge threshold u/U_inf (contour level is hard-coded as 0.95 below)
j = 1;  % pitch-case index (only one case)

%Location X/D = Loop
% Loop over the selected planes (here only X/D = 1, i.e. i = 2).
for i = find(location == 1)
        exp_name = sprintf('data_structures_lab_scale_test/Pitch_0_plane_%gD.mat', location(i));  % measured plane at X/D = location(i)
        nexttile(tcl)
        load(exp_name)
        surf(stitched_data.y, stitched_data.z, stitched_data.Ux/U, 'edgealpha', 0);  % experiment: u/U_inf over (Y/D, Z/D)
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
        % quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps1(i,j).v_quiver/U, x_eps1(i,j).w_quiver/U, 10*zeros(length(x_eps1(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(stitched_data.y, stitched_data.z, stitched_data.Ux/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        ylabel(sprintf('X/D = %g',location(i)))
        title('Experiment')

        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2(i,j).v_quiver/U, x_eps2(i,j).w_quiver/U, 10*zeros(length(x_eps2(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        title('eps/delta = 2')

        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2_ds(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2_ds(i,j).v_quiver/U, x_eps2_ds(i,j).w_quiver/U, 10*zeros(length(x_eps2_ds(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2_ds(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        title('eps/delta = 2, dynamic stall')

    

        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2_ds_fc(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2_ds_fc(i,j).v_quiver/U, x_eps2_ds_fc(i,j).w_quiver/U, 10*zeros(length(x_eps2_ds_fc(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2_ds_fc(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        title('eps/delta = 2 dynamic stall & flow curvature')
end

cx = caxis;
cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
colorbarpos(1) = 0.95;
colorbarpos(2) = 0.14;
cbar.Label.VerticalAlignment = 'baseline';
cbar.Label.Position = [0.1 1.22];
cbar.Label.Rotation = 0;
ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 16)
set(cbar,'Position',colorbarpos);
caxis([0.2, 1.2])

daspect([1 1 1])
% xlabel(tcl, 'Y/D', 'FontSize', 12, 'interpreter', 'latex');
% ylabel(tcl, 'Z/D', 'FontSize', 12, 'interpreter', 'latex');

% exportgraphics(VelocityContour, sprintf('figures_poster/xrotor_vel_contour_xd_%g_colourbar.png',location(i)), 'Resolution', 1200);


%% Plot alpha
% Geometric (induction-free) angle of attack of a blade element: alpha = atan(sin(theta)/(lambda + cos(theta)))
% with lambda = 5.5 (5.55 in plot_ALM_lab_scale_rotor_performance.m); valid at the blade tip, where the local speed
% ratio equals lambda, and for theta = 0 where the blade advances against the wind (Phys. Fluids 2024 convention).
% NOTE: no new figure is opened, so this curve is drawn into the current (last) axes.
theta = linspace(0, 360, 36);  % azimuth theta [deg], 36 points
alpha = atand(sind(theta)./(5.5 + cosd(theta)));

plot(theta, alpha)