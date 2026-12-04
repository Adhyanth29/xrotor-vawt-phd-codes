% plot_ALM_lab_scale_X_rotor.m - wake validation figures for the lab-scale X-Rotor (0.6 m tip diameter) ALM
% (turbinesFoam) simulations against the wind-tunnel measurements ('Experiment'). Part of the PhD thesis (lab-scale ALM validation), author-confirmed.
% (An unused variable path_thesis points to Publications/Thesis/sensitivity_thesis; the figures are saved to
% figures_sensitivity.)
% Figures (all u/U_inf on cross-stream Y/D-Z/D planes unless stated):
%   1. epsilon_sensitivity.png  - 3 x 5 tiles: rows X/D = 1, 3, 5; columns experiment, ALM eps/Delta_grid = 1, 2, 3, 4.
%   2. dynamic_sensitivity.png  - 3 x 4: experiment, ALM baseline (no dynamic stall), with dynamic stall, with
%      flow-curvature correction.
%   3. polar_sensitivity.png    - 3 x 3: experiment, ALM with XFOIL polar (Re 3e4), ALM with Sheldahl & Klimas (1981)
%      polar (Re 4e4).
%   4. vel_slices_sensitivity.eps - 1 x 6: vertical profiles u/U_inf(Z/D) at Y = 0 for X/D = 1..6 (experiment vs the two
%      polar variants).
%   5. pitch_contours.png       - 2 x 3: experiment (top) vs ALM (bottom) at X/D = 1 for blade pitch -10/0/+10 deg.
%   6. setup_illustration.png   - 3D sketch of the computational domain, boundaries and refinement zones.
% All figures are written to the relative folder figures_sensitivity (backslash separators in most paths).
% Inputs (data_structures_lab_scale_test/, struct arrays (i,j) with i = plane index into location = 0:10 = X/D,
%          fields uq, v_quiver, w_quiver [m/s] on the grids yq_x, zq_x / y_quiver_x, z_quiver_x [m]):
%    x_eps2.mat        - create_data_structure_X_rotor_lab_scale.m: cases XRotor_pitch<b>_eps2_DS_NFC_Re3e4, j = pitch
%                        index -10/0/+10 deg (dynamic stall on, no flow curvature, XFOIL Re 3e4 polar);
%                        NOTE: create_data_structure_X_rotor_lab_scale_eps_variation.m saves a different x_eps2.mat
%                        (case XRotor_pitch0_eps2, one column) under the same name; this script needs the 3-column
%                        pitch version (it uses x_eps2(i, 2) as the pitch-0 dynamic-stall case);
%    x_eps2_no_ds.mat  - create_data_structure_X_rotor_lab_scale_no_ds.m: XRotor_pitch0_eps2 (j = 1);
%    x_eps1, x_eps2_fc, x_eps2_sheldahl, x_eps3, x_eps4, x_eps5 - create_data_structure_X_rotor_lab_scale_eps_variation.m
%                        (pitch 0 only, j = 1; the eps3-5 reads are commented out there, so those .mat files must
%                        already exist);
%    Pitch_<beta>_plane_<n>D.mat - measured planes, struct 'stitched_data' with y, z (see below) and
%                        Ux [m/s]; colour.mat, tud.mat; create_XROTOR_3D.m + NACA0018.xlsx for the sketch.
%                        (y, z are plotted directly as Y/D, Z/D, so they are presumably already normalised by D.)
% Coordinates: rotor centred at Y = 0, Z = 0 at the blade root (cross-beam).
% Operating point: lambda = 5.55 (plot_ALM_lab_scale_rotor_performance.m), U = 2.7 m/s, c = 0.03 m, i.e. a tip chord
% Reynolds number lambda*U*c/nu of about 3e4 (nu = 1.5e-5 m^2/s). 'Re8e4' in the data file / polar names of the
% underlying cases is a label only (author-confirmed), not the operating Reynolds number.
% Which side is windward (Y > 0 in the papers) has not been verified for these lab-scale cases.
clear all

%% Load the data
load data_structures_lab_scale_test/x_eps2.mat
load data_structures_lab_scale_test/yq_x.mat
load data_structures_lab_scale_test/zq_x.mat
load data_structures_lab_scale_test\y_quiver_x.mat
load data_structures_lab_scale_test\z_quiver_x.mat

%% Load the sensitivity data for epsilon
load data_structures_lab_scale_test/x_eps1.mat
load data_structures_lab_scale_test\x_eps2_no_ds.mat
load data_structures_lab_scale_test\x_eps2_fc.mat
load data_structures_lab_scale_test/x_eps3.mat
load data_structures_lab_scale_test/x_eps4.mat
load data_structures_lab_scale_test/x_eps5.mat

%% Load the content for polars
load data_structures_lab_scale_test\x_eps2_sheldahl.mat

%% Load the colour matrices
load colour.mat
load tud.mat

%%
% Lab-scale X-Rotor constants.
D_x = 0.6;  % tip diameter [m]
AR = 0.857;  % aspect ratio H/D [-]
H_x = D_x*AR;  % rotor height [m]
U = 2.7;  % freestream velocity [m/s]
chord_x = 0.03;  % chord [m] (not used here)
A = 0.0612 + 0.13;   % frontal area [m^2]: lower (~0.061) + upper (~0.13) trapezoid (not used here)
location = 0:10;  % plane labels X/D = 0..10 (index i)
pitch = -10:10:10;  % pitch offsets [deg] (index j of x_eps2 and of the experiment files)

%% Path to the thesis figures
path_thesis = "C:\Users\adhyanthgiriaj\OneDrive - Delft University of Technology\PhD Content\Publications\Thesis\sensitivity_thesis\";  % NOTE: hard-coded absolute path, not used in this script


%% Sensitivity to epsilon
% Figure 1: eps/Delta_grid sensitivity. Common tile styling (also in the following figures): u/U_inf with jet (9
% levels, 0.2-1.2); dashed polygon = X-Rotor frontal outline drawn with full-scale proportions normalised by D
% (root half-width 25/150, upper blade 100/150 at 30 deg cone, lower blade 65/150 at 50 deg cone; the lab-scale blade
% lengths in plot_ALM_lab_scale_rotor_performance.m are 0.375 m and 0.238 m, i.e. 0.625 D and 0.40 D, so the outline
% is approximate); black line =
% u/U_inf = 0.95 iso-contour (wake edge); grey arrows = in-plane velocity (v, w)/U_inf (ALM only, scale 1.25).
% Lines/arrows are lifted to z = 10 to show above the surface in view(2).
EpsilonSensitivityContour = figure('position', [100, 100, 1300, 700], 'renderer', 'OpenGL');
tcl = tiledlayout(3,5, 'TileSpacing', 'tight', Padding='tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
a = 9;  % number of colour levels
cmp = jet(a);
colormap(cmp)

u_cutoff = 0.95;  % wake-edge threshold u/U_inf (the contour level is hard-coded as 0.95)
j = 1;  % pitch index used for the j = 1 data sets (pitch 0 for the eps/FC/Sheldahl structures)

%Location X/D = Loop
% Rows: X/D = 1, 3, 5 (i = 2:2:6); the experiment file is the pitch-0 plane (pitch(j+1) = 0 with j = 1).
for i = find(location == 1):2:find(location == 5)
        exp_name = sprintf('data_structures_lab_scale_test/Pitch_%g_plane_%gD.mat', pitch(j+1), location(i));  % measured plane file for pitch 0 at X/D = location(i)
        nexttile(tcl)
        load(exp_name)
        surf(stitched_data.y, stitched_data.z, stitched_data.Ux/U, 'edgealpha', 0);  % experiment: u/U_inf over (Y/D, Z/D)
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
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
        yticklabels([-1:0.5:1.5])
        ylabel(sprintf('X/D = %g',location(i)), FontSize=13)
        title('Experiment', Interpreter='latex', FontSize=16)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end


        % ALM eps/Delta_grid = 1 (pitch 0; case folder without DS/FC tag, presumably no dynamic stall).
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps1(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps1(i,j).v_quiver/U, x_eps1(i,j).w_quiver/U, 10*zeros(length(x_eps1(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps1(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('$\epsilon/\Delta$ = 1', Interpreter='latex', FontSize=16)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        % ALM eps/Delta_grid = 2 (pitch 0; case folder without DS/FC tag, presumably no dynamic stall).
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2_no_ds(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2_no_ds(i,j).v_quiver/U, x_eps2_no_ds(i,j).w_quiver/U, 10*zeros(length(x_eps2_no_ds(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2_no_ds(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('$\epsilon/\Delta$ = 2', Interpreter='latex', FontSize=16)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        % ALM eps/Delta_grid = 3.
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps3(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps3(i,j).v_quiver/U, x_eps3(i,j).w_quiver/U, 10*zeros(length(x_eps3(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps3(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('$\epsilon/\Delta$ = 3', Interpreter='latex', FontSize=16)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        % ALM eps/Delta_grid = 4 (the eps/Delta_grid = 5 tile below is commented out).
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps4(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps4(i,j).v_quiver/U, x_eps4(i,j).w_quiver/U, 10*zeros(length(x_eps4(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps4(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('$\epsilon/\Delta$ = 4', Interpreter='latex', FontSize=16)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        % nexttile(tcl)
        % surf(yq_x/D_x, zq_x/D_x, x_eps5(i,j).uq/U, 'edgealpha', 0);
        % xlim([-1.5, 1.5])
        % ylim([-1, 1.5])
        % hold on
        % plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        % quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps5(i,j).v_quiver/U, x_eps5(i,j).w_quiver/U, 10*zeros(length(x_eps5(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        % contour3(yq_x/D_x, zq_x/D_x, x_eps5(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        % axis on
        % box off
        % % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        % view(2)
        % caxis([0.2, 1.2])
        % daspect([1 1 1])
        % xticklabels([])
        % yticklabels([])
        % title('$\epsilon/\Delta$ = 5', Interpreter='latex', FontSize=14)
        % if i~=find(location == 1)
        %     title('')
        % end
        % if i==find(location == 5)
        %     xticklabels([-1.5:0.5:1.5])
        % end

end

% Shared colour bar placed in the east tile of the layout.
cx = caxis;
cbar = colorbar('eastoutside');
cbar.Layout.Tile = 'east';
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
xlabel(tcl, 'Y/D [-]', 'FontSize', 14, 'interpreter', 'latex');
ylabel(tcl, 'Z/D [-]', 'FontSize', 14, 'interpreter', 'latex');

exportgraphics(EpsilonSensitivityContour, 'figures_sensitivity\epsilon_sensitivity.png', 'Resolution', 600);


%% Sensitivity to dynamic stall and flow curvature
% Figure 2: sensitivity to the unsteady corrections at eps/Delta_grid = 2, pitch 0: experiment, ALM baseline
% (x_eps2_no_ds), dynamic stall (x_eps2(:, j+1) = pitch-0 column of the DS data set) and flow curvature (x_eps2_fc).
% Case folders: baseline XRotor_pitch0_eps2; 'Dynamic Stall' XRotor_pitch0_eps2_DS_NFC_Re3e4; 'Flow curvature'
% XRotor_pitch0_eps2_NDS_FC, i.e. flow curvature WITHOUT dynamic stall. The DS case carries the extra tag 'Re3e4',
% so it may differ from the baseline in the polar as well (not determinable from the scripts).
DynamicsSensitivityContour = figure('position', [100, 100, 1050, 750], 'renderer', 'OpenGL');
tcl = tiledlayout(3,4, 'TileSpacing', 'tight', Padding='tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
a = 9;
cmp = jet(a);
colormap(cmp)

u_cutoff = 0.95;
j = 1;

%Location X/D = Loop
for i = find(location == 1):2:find(location == 5)
        exp_name = sprintf('data_structures_lab_scale_test/Pitch_%g_plane_%gD.mat', pitch(j+1), location(i));
        nexttile(tcl)
        load(exp_name)
        surf(stitched_data.y, stitched_data.z, stitched_data.Ux/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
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
        yticklabels([-1:0.5:1.5])
        ylabel(sprintf('X/D = %g',location(i)))
        title('Experiment', Interpreter='latex', FontSize=12)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        %Baseline no DS
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2_no_ds(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2_no_ds(i,j).v_quiver/U, x_eps2_no_ds(i,j).w_quiver/U, 10*zeros(length(x_eps2_no_ds(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2_no_ds(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('ALM Baseline', Interpreter='latex', FontSize=12)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        %Case with DS
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2(i,j+1).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2(i,j+1).v_quiver/U, x_eps2(i,j+1).w_quiver/U, 10*zeros(length(x_eps2(i,j+1).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2(i,j+1).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('Dynamic Stall', Interpreter='latex', FontSize=12)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        %Case with FC
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2_fc(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2_fc(i,j).v_quiver/U, x_eps2_fc(i,j).w_quiver/U, 10*zeros(length(x_eps2_fc(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2_fc(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('Flow curvature', Interpreter='latex', FontSize=12)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end
        

end

cx = caxis;
cbar = colorbar('eastoutside');
cbar.Layout.Tile = 'east';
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
xlabel(tcl, 'Y/D [-]', 'FontSize', 12, 'interpreter', 'latex');
ylabel(tcl, 'Z/D [-]', 'FontSize', 12, 'interpreter', 'latex');

exportgraphics(DynamicsSensitivityContour, 'figures_sensitivity\dynamic_sensitivity.png', 'Resolution', 600);


%% Sensitivity to airfoil data information
% Figure 3: sensitivity to the input polar, pitch 0: experiment, XFOIL Re 3e4 polar with dynamic stall
% (x_eps2(:, j+1)) and the Sheldahl & Klimas (1981) Re 4e4 polar (x_eps2_sheldahl).
% NOTE: the Sheldahl case folder is ..._NDS_NFC_Sheldahl_polar (no dynamic stall), the XFOIL tile is the DS case,
% so the two ALM columns differ in the dynamic-stall setting as well as in the polar.
PolarSensitivityContour = figure('position', [100, 100, 850, 750], 'renderer', 'OpenGL');
tcl = tiledlayout(3,3, 'TileSpacing', 'tight', Padding='tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
a = 9;
cmp = jet(a);
colormap(cmp)

u_cutoff = 0.95;
j = 1;

%Location X/D = Loop
for i = find(location == 1):2:find(location == 5)
        exp_name = sprintf('data_structures_lab_scale_test/Pitch_%g_plane_%gD.mat', pitch(j+1), location(i));
        nexttile(tcl)
        load(exp_name)
        surf(stitched_data.y, stitched_data.z, stitched_data.Ux/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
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
        yticklabels([-1:0.5:1.5])
        ylabel(sprintf('X/D = %g',location(i)))
        title('Experiment', Interpreter='latex', FontSize=12)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        %Baseline DS
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2(i,j+1).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2(i,j+1).v_quiver/U, x_eps2(i,j+1).w_quiver/U, 10*zeros(length(x_eps2(i,j+1).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2(i,j+1).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('XFoil Re 30K', Interpreter='latex', FontSize=12)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end

        %Sheldahl polars
        nexttile(tcl)
        surf(yq_x/D_x, zq_x/D_x, x_eps2_sheldahl(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2_sheldahl(i,j).v_quiver/U, x_eps2_sheldahl(i,j).w_quiver/U, 10*zeros(length(x_eps2_sheldahl(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x_eps2_sheldahl(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis on
        box off
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])
        daspect([1 1 1])
        xticklabels([])
        yticklabels([])
        title('S and K (1981) Re 40K', Interpreter='latex', FontSize=12)
        if i~=find(location == 1)
            title('')
        end
        if i==find(location == 5)
            xticklabels([-1.5:0.5:1.5])
        end
        

end

cx = caxis;
cbar = colorbar('eastoutside');
cbar.Layout.Tile = 'east';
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
xlabel(tcl, 'Y/D [-]', 'FontSize', 12, 'interpreter', 'latex');
ylabel(tcl, 'Z/D [-]', 'FontSize', 12, 'interpreter', 'latex');

exportgraphics(PolarSensitivityContour, 'figures_sensitivity\polar_sensitivity.png', 'Resolution', 600);
%% Quantifying the sensitivity to inputs

% Figure 4: vertical profiles of u/U_inf along Z/D at the rotor centreline Y = 0 for X/D = 1..6.
VelocitySlices = figure('position', [100, 100, 1000, 300], 'renderer', 'painters');
tcl = tiledlayout(1,6, 'TileSpacing', 'compact', Padding='tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions

%Isolate the array where Y/D = 0
% NOTE: exact floating-point comparison; returns the grid column where yq_x is exactly 0 (empty if the grid
% does not contain 0 exactly).
mask_center = yq_x == 0;

j = 1;

%Location X/D = Loop
for i = find(location == 1):1:find(location == 6)
    nexttile(tcl)
    box on
    exp_name = sprintf('data_structures_lab_scale_test/Pitch_%g_plane_%gD.mat', pitch(j+1), location(i));
    load(exp_name)
    %Isolating the Y/D = 0 (or minimum) for experiments
    y_exp = stitched_data.y;
    % Experiment: column(s) of the measured plane closest to Y = 0.
    mask_exp = abs(stitched_data.y) == min(min(abs(y_exp)));
    % Measured u/U_inf at Y ~ 0.
    vel_exp = stitched_data.Ux(mask_exp)/U; %get the velocity at this value

    vel_baseline = x_eps2(i,j+1).uq(mask_center)/U;  % ALM, dynamic stall + XFOIL Re 3e4 polar, pitch 0
    vel_sheldahl = x_eps2_sheldahl(i,j).uq(mask_center)/U;  % ALM, Sheldahl & Klimas polar, pitch 0

    hold on
    %Plot experiment
    plot(vel_exp, stitched_data.z(:,1), '--', color = tud.black, DisplayName='Experiment');
    %Plot baseline
    plot(vel_baseline, zq_x(:,1)/D_x, '-', color = tud.raspberry, DisplayName='XFoil Re 30K');
    %Plot sheldahl
    plot(vel_sheldahl, zq_x(:,1)/D_x, '-', color = tud.cyan, DisplayName='S \& K (1981) 40K');
    title(sprintf('X/D = %g', location(i)), Interpreter='latex', FontSize=11)
    xlim([0, 1.2])
    ylim([-1, 1])
    xticks([0:0.4:1.2])
    yticks([-1:0.5:1])

    if i == find(location == 6)
        legend(Location='best', AutoUpdate='off', FontSize= 9, Interpreter='latex')
    end
    if i ~= find(location == 1)
        yticklabels([])
    end
    set(gca, fontsize = 10)
end
ylabel(tcl, 'Z/D [-]', 'FontSize', 14, 'interpreter', 'latex');
xlabel(tcl, '$u/U_{\infty}$ [-]', 'FontSize', 14, 'interpreter', 'latex');

exportgraphics(VelocitySlices, 'figures_sensitivity\vel_slices_sensitivity.eps', 'ContentType','vector');


%% Pitch offset plot

% Figure 5: pitch offsets at X/D = 1. Column-major tiles: for each pitch j (-10, 0, +10 deg) the experiment
% (top) and the ALM with dynamic stall and XFOIL Re 3e4 polar (x_eps2(i,j), bottom).
PitchContours = figure('position', [100, 100, 900, 550], 'renderer', 'painters');
tcl = tiledlayout(2,3, 'TileSpacing', 'compact', Padding='tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions

tcl.TileIndexing = 'columnmajor';
a = 9;
cmp = jet(a);
colormap(cmp)

u_cutoff = 0.95;

j = 1;
i = find(location == 1);  % plane X/D = 1

%Location X/D = Loop
for j = 1:3
    exp_name = sprintf('data_structures_lab_scale_test/Pitch_%g_plane_%gD.mat', pitch(j), location(i));
    nexttile(tcl)
    load(exp_name)
    surf(stitched_data.y, stitched_data.z, stitched_data.Ux/U, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([-1, 1.5])
    hold on
    plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
    % quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps1(i,j).v_quiver/U, x_eps1(i,j).w_quiver/U, 10*zeros(length(x_eps1(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
    contour3(stitched_data.y, stitched_data.z, stitched_data.Ux/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    axis on
    box off
    view(2)
    caxis([0.2, 1.2])
    daspect([1 1 1])
    xticklabels([])
    yticklabels([])
    title(sprintf('$\\beta = %g^\\circ$', pitch(j)), Interpreter='latex', FontSize=13)
    if j == 1
       ylabel('Experiment', Interpreter='latex', FontSize=12)
       yticklabels([-1:0.5:1.5])
    end

    %Baseline DS
    nexttile(tcl)
    surf(yq_x/D_x, zq_x/D_x, x_eps2(i,j).uq/U, 'edgealpha', 0);
    xlim([-1.5, 1.5])
    ylim([-1, 1.5])
    hold on
    plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)           
    quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_eps2(i,j).v_quiver/U, x_eps2(i,j).w_quiver/U, 10*zeros(length(x_eps2(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
    contour3(yq_x/D_x, zq_x/D_x, x_eps2(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    axis on
    box off
    view(2)
    caxis([0.2, 1.2])
    daspect([1 1 1])
    xticks([-1.5:0.5:1.5])
    yticklabels([])
    if j == 1
       ylabel('XFoil Re 30K', Interpreter='latex', FontSize=12)
       yticklabels([-1:0.5:1.5])
    end
end

cx = caxis;
cbar = colorbar('eastoutside');
cbar.Layout.Tile = 'east';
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
xlabel(tcl, 'Y/D [-]', 'FontSize', 12, 'interpreter', 'latex');
ylabel(tcl, 'Z/D [-]', 'FontSize', 12, 'interpreter', 'latex');

exportgraphics(PitchContours, 'figures_sensitivity\pitch_contours.png', 'Resolution', 600);

%% Create the illustration for the boundary conditions and setup
% Figure 6: sketch of the simulation set-up in units of D: X-Rotor (full-scale 3D sketch geometry, D = 150 used
% only for normalisation), domain outline -5..15 D (X), +/-4 D (Y), +/-3.5 D (Z), boundary labels, and two
% refinement boxes: X/D -1..7, |Y|,|Z| <= 1 D (cyan, labelled 'Zone 2') and X/D -1.5..11, |Y|,|Z| <= 1.5 D
% (magenta, labelled 'Zone 1').
SimulationLayoutIllustration = figure('position',[200,200,850,450],'renderer','OpenGL');
% Create turbine geometry
j = 2;      % not used below
tower_height = 60;  % tower height of the sketch [m]
tower_diameter = 8;  % tower diameter of the sketch [m]
D = 150;  % full-scale X-Rotor diameter used to normalise the sketch [m]
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, 150, 50, 0, "NACA0018.xlsx", [10,5], [14,7], [0.25,0.5], 100, 62.5, 0, 30, 50);
% Draw turbines
hold on
% turbine drawing code here (unchanged, but prefix each surf with ax(j))
% e.g., surf(ax(j), h_rotor.tower.x/D, ...)

%H-Rotor 1st turbine
transpareny = 1;
rotor_colour = 'k';             
surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)
hold on               
daspect([1 1 1])
surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)
surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)

surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)
surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)
surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)
surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)
grid on
box on
axis on


%Define the simulated domain

x_domain = [-5 15];  % domain extent in X [D]
y_domain = [-4 4];  % domain extent in Y [D]
z_domain = [-3.5 3.5];   % domain extent in Z [D]

% Domain1..Domain4: closed outlines [m] of the bottom, the two side and the top boundary faces.
Domain1 = D*[x_domain(1) x_domain(2) x_domain(2) x_domain(1) x_domain(1);  % X coordinates
          y_domain(1) y_domain(1) y_domain(2) y_domain(2) y_domain(1);  % Y coordinates
          z_domain(1)    z_domain(1)    z_domain(1)    z_domain(1) z_domain(1);  %Z coordinates
          ];

Domain2 = D*[x_domain(1) x_domain(2) x_domain(2) x_domain(1) x_domain(1);  % X coordinates
          y_domain(1) y_domain(1) y_domain(1) y_domain(1) y_domain(1);  % Y coordinates
          z_domain(1)    z_domain(1)    z_domain(2)    z_domain(2) z_domain(1);  %Z coordinates
          ];

Domain3 = D*[x_domain(1) x_domain(2) x_domain(2) x_domain(1) x_domain(1);  % X coordinates
          y_domain(2) y_domain(2) y_domain(2) y_domain(2) y_domain(2);  % Y coordinates
          z_domain(1)    z_domain(1)    z_domain(2)    z_domain(2) z_domain(1);  %Z coordinates
          ];

Domain4 = D*[x_domain(1) x_domain(2) x_domain(2) x_domain(1) x_domain(1);  % X coordinates
          y_domain(1) y_domain(1) y_domain(2) y_domain(2) y_domain(1);  % Y coordinates
          z_domain(2)    z_domain(2)    z_domain(2)    z_domain(2) z_domain(2);  %Z coordinates
          ];

% Plot the rectangle
plot3(Domain1(1,:)/D, Domain1(2,:)/D, Domain1(3,:)/D+0.01, 'k', LineStyle='-', LineWidth=1.2)
plot3(Domain2(1,:)/D, Domain2(2,:)/D, Domain2(3,:)/D+0.01, 'k', LineStyle='-', LineWidth=1.2)
plot3(Domain3(1,:)/D, Domain3(2,:)/D, Domain3(3,:)/D+0.01, 'k', LineStyle='-', LineWidth=1.2)
plot3(Domain4(1,:)/D, Domain4(2,:)/D, Domain4(3,:)/D+0.01, 'k', LineStyle='-', LineWidth=1.2)

%Draw the super refined region

% Box limits
x_min = -1;  x_max = 7;   % X/D range
y_min = -1; y_max =  1;   % Y/D range
z_min = -1;  z_max =  1;   % Z/D range

% Define vertices for each face
faces = {
    % Bottom
    [x_min x_max x_max x_min], [y_min y_min y_max y_max], [z_min z_min z_min z_min];
    % Top
    [x_min x_max x_max x_min], [y_min y_min y_max y_max], [z_max z_max z_max z_max];
    % Front
    [x_min x_max x_max x_min], [y_min y_min y_min y_min], [z_min z_min z_max z_max];
    % Back
    [x_min x_max x_max x_min], [y_max y_max y_max y_max], [z_min z_min z_max z_max];
    % Left
    [x_min x_min x_min x_min], [y_min y_max y_max y_min], [z_min z_min z_max z_max];
    % Right
    [x_max x_max x_max x_max], [y_min y_max y_max y_min], [z_min z_min z_max z_max];
};

% Draw faces
hold on
for i = 1:size(faces,1)
    fill3(faces{i,1}, faces{i,2}, faces{i,3}, 'c', ...
          'FaceAlpha', 0.2, 'EdgeColor', 'k');
end

%Draw the refined region

% Box limits
x_min = -1.5;  x_max = 11;   % X/D range
y_min = -1.5; y_max =  1.5;   % Y/D range
z_min = -1.5;  z_max =  1.5;   % Z/D range

% Define vertices for each face
faces = {
    % Bottom
    [x_min x_max x_max x_min], [y_min y_min y_max y_max], [z_min z_min z_min z_min];
    % Top
    [x_min x_max x_max x_min], [y_min y_min y_max y_max], [z_max z_max z_max z_max];
    % Front
    [x_min x_max x_max x_min], [y_min y_min y_min y_min], [z_min z_min z_max z_max];
    % Back
    [x_min x_max x_max x_min], [y_max y_max y_max y_max], [z_min z_min z_max z_max];
    % Left
    [x_min x_min x_min x_min], [y_min y_max y_max y_min], [z_min z_min z_max z_max];
    % Right
    [x_max x_max x_max x_max], [y_min y_max y_max y_min], [z_min z_min z_max z_max];
};

% Draw faces
hold on
for i = 1:size(faces,1)
    fill3(faces{i,1}, faces{i,2}, faces{i,3}, 'm', ...
          'FaceAlpha', 0.05, 'EdgeColor', 'k');
end


%Labels for the boundaries
text(-7, -1.2, 1, 'Inlet',Interpreter='latex', FontSize=12);
text(0, 0, 5.2, 'Top',Interpreter='latex', FontSize=12);
text(12, 0.5, -3, 'Ground',Interpreter='latex', FontSize=12);
text(10, 1.5, 2.5, 'Sides',Interpreter='latex', FontSize=12);
text(15, 1.3, 0, 'Outlet',Interpreter='latex', FontSize=12);
text(8, 0, 0.2, 'Zone 1',Interpreter='latex', FontSize=12, Color='m');
text(4, 0, 0.2, 'Zone 2',Interpreter='latex', FontSize=12, Color=colour.pastel_blue, FontWeight='bold');

xlim([-5 15])
ylim([-4 4])
yticks([-4:2:4])
zlim([-3.5 3.51])
zticks([-3.5:1.75:3.5])
view([-3 -4.5 2.5])

xlabel('$X/D$ [-]', Interpreter='latex');
ylabel('$Y/D$ [-]', Interpreter='latex');
zlabel('$Z/D$ [-]', Interpreter='latex');

exportgraphics(SimulationLayoutIllustration, sprintf('figures_sensitivity/setup_illustration.png'), 'Resolution', 600);