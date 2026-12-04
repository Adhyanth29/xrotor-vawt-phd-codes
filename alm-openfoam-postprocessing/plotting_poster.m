% plotting_poster.m - poster versions of the full-scale H-Rotor vs X-Rotor ALM wake figures. Not a paper figure script: it
% re-plots the workspace data of plotting_ALM_X_vs_H.m into figures_poster/ (which poster is not stated): single-plane
% u/U_inf and omega_x D/U_inf contours with only the wake / vortex cores shown,
% a 4 x 4 velocity-vorticity panel for one pitch case, and the available-power curves C_AP(y_0/D).
% Outputs: figures_poster/xrotor_vort_contour_xd_<n>.png, hrotor_vel_contour_xd_<n>.png,
%          hrotor_vort_contour_xd_<n>_colourbar.png, vel_vort_contour_pitch_<beta>.png (1200 dpi) and
%          Available_Power.emf ('xd' in the names is the plane label n, which indexes X/L planes).
% NOTE: this script does not load its data. It expects the workspace left by plotting_ALM_X_vs_H.m (run that
% first, at least its load and constants sections): h, x (struct arrays (i,j) = (plane index into location = 0:10,
% i.e. X/L = 0..10; pitch index -10/0/+10 deg)), yq_x, zq_x, y_quiver_x, z_quiver_x, yq_h, zq_h, y_quiver_h,
% z_quiver_h [m], U, D_x, D_h, AR, A, pitch. Also needs tud.mat, colour.mat (poster_green, poster_blue) and brewermap.m.
location = 0:10;  % plane labels X/L = 0..10 (index i of h and x)
load tud  % loads struct 'tud' (TU Delft house colours)
load colour
%% Streamwise velocity for poster - XRotor
% X-Rotor, u/U_inf at X/L = 5, pitch +10 deg (j = 3). Values above u_cutoff = 0.95 are hidden (NaN) so only the
% wake is coloured; the two top colour bins (u/U_inf from 1.0 to 1.2) are set to white (no effect here, those values
% are NaN). Dashed = X-Rotor frontal outline (full-scale
% proportions normalised by D: root half-width 25/150, upper blade 100/150 at 30 deg, lower 65/150 at 50 deg);
% black line = u/U_inf = 0.95 contour (wake edge).
VelocityContour = figure('position',[50,50,900,900],'renderer', 'OpenGL');
% tcl = tiledlayout(4,3, 'TileSpacing', 'tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
a = 10;  % number of colour levels
cmp = jet(a);
colormap(cmp)

u_cutoff = 0.95;  % u/U_inf above which the contour is hidden

i = find(location == 5);  % plane index of X/L = 5
j = 3;  % pitch index 3 = +10 deg
        uq_normalised = x(i,j).uq/U;
        uq_normalised(uq_normalised > u_cutoff) = nan;

        surf(yq_x/D_x, zq_x/D_x, uq_normalised, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
        % quiver3(y_quiver/D_x, z_quiver/D_x, 10*ones(length(z_quiver)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.75, 'color', tud.grey)
        contour3(yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        axis off
        box off

        % xlabel('Y/D')
        % ylabel('Z/D')
        % yticks([ ])
        % yticks([-1.5:0.5:1.5])
        % xticks([-1.5:0.5:1.5])
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        view(2)
        caxis([0.2, 1.2])

        cx = caxis;
        cbar = colorbar('eastoutside');
        index = round(1 + (a-1)/diff(cx)*(1.1 - cx(1)));  % = 9 for a = 10 and caxis [0.2 1.2]: colour bins 9-10 (u/U_inf >= 1.0) are set to white
        cmp(index:end,:) = 1;
        colormap(cmp)
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.89;
        colorbarpos(2) = 0.14;
        cbar.Label.VerticalAlignment = 'baseline';
        cbar.Label.Position = [0.1 1.22];
        cbar.Label.Rotation = 0;
        ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 20)
        set(cbar,'Position',colorbarpos);
        caxis([0.2, 1.2])

        % txt = {sprintf('X/D = %g', location(i))};
        % text(1.6, 0, 50, txt, 'FontSize', 12, 'interpreter', 'latex')

% xlabel(tcl, 'Y/D', 'FontSize', 12, 'interpreter', 'latex');
% ylabel(tcl, 'Z/D', 'FontSize', 12, 'interpreter', 'latex');

% exportgraphics(VelocityContour, sprintf('figures_poster/xrotor_vel_contour_xd_%g_colourbar.png',location(i)), 'Resolution', 1200);

%% Streamwise vorticity for poster - X-Rotor

% X-Rotor, omega_x D/U_inf at X/L = 1, pitch +10 deg; |omega_x D/U_inf| < 0.05 is hidden so only vortex
% cores show. Grey arrows = in-plane velocity (v, w)/U_inf.
% NOTE: the surface uses the H-Rotor grid yq_h, zq_h divided by D_x with the X-Rotor data; both grids have the
% same number of points, but the plotted extent is then +/-1.5*D_h/D_x instead of +/-1.5 (check before reuse).
VorticityContour = figure('position',[50,50,900,900],'renderer','OpenGL');
colormap(brewermap(11,'-RdBu'))

vort_cutoff_min = -0.05;  % omega_x D/U_inf band hidden as 'no vortex'
vort_cutoff_max = 0.05;

i = find(location == 1);
j = 3;

vort_normalised = x(i,j).vortq/U*D_x;  % omega_x D/U_inf (normalised streamwise vorticity)
vort_normalised(vort_normalised< vort_cutoff_max & vort_normalised > vort_cutoff_min) = nan;

surf(yq_h/D_x, zq_h/D_x, vort_normalised, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1, 'color', tud.grey)
contour3(yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
axis off
box off

% xlabel('Y/D [-]')
% ylabel('Z/D [-]')
% xticks([-1.5:0.5:1.5])
% yticks([-1.5:0.5:1.5])
% title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
caxis([-2, 2])
view(2)

% cbar = colorbar('eastoutside');
% cbar.AxisLocation = 'out';
% colorbarpos=cbar.Position;
% colorbarpos(1) = 0.9;
% colorbarpos(2) = 0.15;
% cbar.Label.VerticalAlignment = 'baseline';
% cbar.Label.Position = [0.1 1.22];
% cbar.Label.Rotation = 0;
% colorbarpos(4)=colorbarpos(4)*0.3;
% ylabel(cbar,'$\overline{\omega}_x D/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
% set(cbar,'Position',colorbarpos);
% caxis([-2, 2])

exportgraphics(VorticityContour, sprintf('figures_poster/xrotor_vort_contour_xd_%g.png',location(i)), 'Resolution', 1200);

%% Streamwise velocity for poster - H-Rotor
% H-Rotor, u/U_inf at X/L = 5, pitch +10 deg, wake-only (u/U_inf > 0.95 hidden); dashed = H-Rotor frontal area.
VelocityContour = figure('position',[50,50,900,900], 'renderer', 'OpenGL');
% tcl = tiledlayout(4,3, 'TileSpacing', 'tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
colormap(jet(10))

u_cutoff = 0.95;

i = find(location == 5);
j = 3;
        uq_normalised = h(i,j).uq/U;
        uq_normalised(uq_normalised > u_cutoff) = nan;

        surf(yq_h/D_h, zq_h/D_h, uq_normalised, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        % quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
        box off
        axis off
        
        % xlabel('Y/D [-]')
        % ylabel('Z/D [-]')
        xticks([])
        yticks([])
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
        view(2)
        caxis([0.2, 1.2])

        
        % cbar = colorbar('northoutside');
        % cbar.AxisLocation = 'out';
        % colorbarpos=cbar.Position;
        % colorbarpos(1) = 0.2;
        % colorbarpos(2) = 0.955;
        % cbar.Label.VerticalAlignment = 'baseline';
        % cbar.Label.Position = [0.1 0.2];
        % ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
        % set(cbar,'Position',colorbarpos);
        % caxis([0.2, 1.2])

        txt = {sprintf('X/D = %g', location(i))};
        % text(1.6, 0, 50, txt, 'FontSize', 12, 'interpreter', 'latex')

% xlabel(tcl, 'Y/D', 'FontSize', 12, 'interpreter', 'latex');
% ylabel(tcl, 'Z/D', 'FontSize', 12, 'interpreter', 'latex');

exportgraphics(VelocityContour, sprintf('figures_poster/hrotor_vel_contour_xd_%g.png',location(i)), 'Resolution', 1200);


%% Streamwise vorticity for poster - H-Rotor

% H-Rotor, omega_x D/U_inf at X/L = 5, pitch +10 deg, |omega_x D/U_inf| < 0.05 hidden.
% NOTE: the surface coordinates are divided by D_x instead of D_h (the outline and contour use D_h).
VorticityContour = figure('position',[50,50,900,900],'renderer','OpenGL');
colormap(brewermap(11,'-RdBu'))

vort_cutoff_min = -0.05;
vort_cutoff_max = 0.05;

i = find(location == 5);
j = 3;

vort_normalised = h(i,j).vortq/U*D_h;
vort_normalised(vort_normalised< vort_cutoff_max & vort_normalised > vort_cutoff_min) = nan;

surf(yq_h/D_x, zq_h/D_x, vort_normalised, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
% quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 0.75, 'color', colour.grey)
contour3(yq_h/D_h, zq_h/D_h, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
box off
axis off

% xlabel('Y/D [-]')
% ylabel('Z/D [-]')
% xticks([-1.5:0.5:1.5])
% yticks([-1.5:0.5:1.5])
% title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
caxis([-2, 2])
view(2)

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
colorbarpos(1) = 0.91;
colorbarpos(2) = 0.15;
cbar.Label.VerticalAlignment = 'baseline';
cbar.Label.Position = [0.1 2.22];
cbar.Label.Rotation = 0;
colorbarpos(4)=colorbarpos(4)*0.7;
ylabel(cbar,'$\overline{\omega}_x D/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 18)
set(cbar,'Position',colorbarpos);
caxis([-2, 2])

exportgraphics(VorticityContour, sprintf('figures_poster/hrotor_vort_contour_xd_%g_colourbar.png',location(i)), 'Resolution', 1200);


%% Streamwise velocity contour plots -- conference plots

% 4 x 4 panel for pitch j = 1 (-10 deg): rows X/L = 1, 3, 5, 7; columns H-Rotor u/U_inf, X-Rotor u/U_inf,
% H-Rotor omega_x D/U_inf, X-Rotor omega_x D/U_inf (vorticity plotted with a minus sign as in
% plotting_ALM_X_vs_H.m). Same as the 'conference plots' of that script, poster font sizes.
for j = 1

    Pitch_contours_velocity_vorticity = figure('position',[200,-10,1080,1080],'renderer','OpenGL');


    tcl = tiledlayout(4,4,'TileSpacing', 'compact');

    for i = 2:2:8

        ax1 = nexttile(tcl);
        surf(yq_h/D_h, zq_h/D_h, h(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.3, 1.3])
        ylim([-1.3, 1.3])
        hold on

        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',1.5)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)


        yticks([-1.5:0.5:1.5])
        if location(i) == 7
            xticks([-1.5:0.5:1.5])
        else
            xticks([])
        end
        if location(i) == 1
            title('H-Rotor', 'interpreter', 'latex', 'fontsize', 12)
        end
        view(2)
        caxis([0.2, 1.2])
        colormap(ax1, jet(10))
        set(gca, 'FontSize', 12')


        ax2 = nexttile(tcl);
        surf(yq_x/D_x, zq_x/D_x, x(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.3, 1.3])
        ylim([-1.3, 1.3])
        hold on

        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',1.5)   
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', colour.grey)
        contour3(yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

    %     ylabel('Z/D [-]')
        yticks([])
        if location(i) == 7
            xticks([-1.5:0.5:1.5])
        else
            xticks([])
        end
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
        view(2)
        caxis([0.2, 1.2])
        if location(i) == 1
            title('X-Rotor', 'interpreter', 'latex', 'fontsize', 12)
        end

        colormap(ax2, jet(10))
        if location(i) == 1
            cbar = colorbar('northoutside');
            cbar.AxisLocation = 'out';
            colorbarpos=cbar.Position;
            colorbarpos(1) = 0.215;
            colorbarpos(2) = 0.96;
            cbar.Label.VerticalAlignment = 'baseline';
            cbar.Label.Position = [-0.02 0.2];
            ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
            set(cbar,'Position',colorbarpos);
            caxis([0.2, 1.2])
        end
        set(gca, 'FontSize', 12')

        
        ax3 = nexttile(tcl);
        surf(yq_h/D_h, zq_h/D_h, -h(i,j).vortq/U*D_h, 'edgealpha', 0);
        xlim([-1.3, 1.3])
        ylim([-1.3, 1.3])
        hold on

        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',1.5)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)

        %     ylabel('Z/D [-]')
        yticks([])
        if location(i) == 7
            xticks([-1.5:0.5:1.5])
        else
            xticks([])
        end
        if location(i) == 1
            title('H-Rotor', 'interpreter', 'latex', 'fontsize', 12)
        end
        caxis([-2, 2])
        view(2)
        colormap(ax3, brewermap(11,'-RdBu'))
        set(gca, 'FontSize', 12')

        
        ax4 = nexttile(tcl);
        surf(yq_x/D_x, zq_x/D_x, -x(i,j).vortq/U*D_x, 'edgealpha', 0);
        xlim([-1.3, 1.3])
        ylim([-1.3, 1.3])
        hold on

        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',1.5)   
        quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', colour.grey)

        %     ylabel('Z/D [-]')
        yticks([])
        if location(i) == 7
            xticks([-1.5:0.5:1.5])
        else
            xticks([])
        end
        % title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
        view(2)
        caxis([-2, 2])
        if location(i) == 1
            title('X-Rotor', 'interpreter', 'latex', 'fontsize', 12)
        end

        colormap(ax4, brewermap(11,'-RdBu'))
        if location(i) == 1
            cbar = colorbar('northoutside');
            cbar.AxisLocation = 'out';
            colorbarpos=cbar.Position;
            colorbarpos(1) = 0.625;
            colorbarpos(2) = 0.96;
            cbar.Label.VerticalAlignment = 'baseline';
            cbar.Label.Position = [-3.25 0.25];
            %colorbarpos(4)=colorbarpos(4)*0.3;
            ylabel(cbar,'$\overline{\omega}_x D/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
            set(cbar,'Position',colorbarpos);
            caxis([-2, 2])
        end
        xlabel(tcl, 'Y/D', 'FontSize', 14, 'interpreter', 'latex');
        ylabel(tcl, 'Z/D', 'FontSize', 14, 'interpreter', 'latex');
        txt = {sprintf('X/L = %g', location(i))};
        set(ax1,'TickLabelInterpreter', 'latex')
        set(ax2,'TickLabelInterpreter', 'latex')
        set(ax3,'TickLabelInterpreter', 'latex')
        set(ax4,'TickLabelInterpreter', 'latex')
        set(gca, 'FontSize', 12')
        text(1.4, 0, 50, txt, 'FontSize', 14, 'interpreter', 'latex')
    end
    exportgraphics(Pitch_contours_velocity_vorticity, sprintf('figures_poster/vel_vort_contour_pitch_%g.png', pitch(j)), 'Resolution', 1200);
%     matlab2tikz(sprintf('figures_torque_2024/vel_vort_contour_pitch_%g.tex', pitch(j)));
end

%% Available Power
% The moving window has specific coordinates of integration for the X-Rotor 
% Available power of a hypothetical downstream turbine (Phys. Fluids 2024 Eq. 3):
% C_AP(y_0) = (1/A) int_S (u/U_inf)^3 dA over the HDT frontal area S shifted laterally by y_0 (5 m steps);
% area of S outside the sampled plane (|Y| > 1.5D) is added as freestream. Computed for all planes
% X/L = 0..10 and the three pitch cases. Unlike plotting_ALM_X_vs_H.m, the grid is not negated here.
y_window_x = min(yq_x(1,:)):5:max(yq_x(1,:));  % lateral offsets y_0 of the HDT centre [m]

%The moving window for the X-turbine 
xrot_y = D_x*[-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6];
xrot_z = D_x*[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0];
area_X = polyarea(xrot_y, xrot_z);  % X-Rotor frontal area of the polygon [m^2] (not used; A is used below)
domain_y = D_x*[-1.5, -1.5, 1.5, 1.5, -1.5];
domain_z = D_x*[-1.5, 1.5, 1.5, -1.5, -1.5];
domain = polyshape(domain_y, domain_z);  % extent of the sampled plane as a polyshape
for i = 1:length(location)
    for j = 1:3
        for k = 1:length(y_window_x)
            mask = inpolygon(yq_x(:,:) - y_window_x(k), zq_x(:,:), xrot_y, xrot_z);  %This gives a mask that returns 1 if the point lies inside moving window
            U_masked = x(i,j).uq.*mask;  % To get the velocities that are only in the mask
%             U_masked(U_masked > U) = U;
            U_masked = U_masked./U;
            y = yq_x(1,:);
            z = zq_x(:,1);
            
            ap = trapz(y, trapz(z, U_masked.^3));  %All the 0 velocites would not contribute to the integration at all
            check_y = (xrot_y + y_window_x(k));
            check_z = xrot_z;
            check_polyshape = polyshape(check_y, check_z);
            check_intersection = intersect(domain, check_polyshape);
            check_area = area(check_intersection);
            if check_area < A
                ap = ap + A - check_area;
            end
            x(i,j).ap(k) = ap/A;
        end
    end
end

% The moving window has specific coordinates of integration H-VAWT
% Same for the H-Rotor HDT (rectangle D_h x AR*D_h).
y_window_h = min(yq_h(1,:)):5:max(yq_h(1,:));

%The moving window for the X-turbine 
hrot_y = D_h*[-0.5, -0.5, 0.5, 0.5, -0.5];
hrot_z = D_h*AR*[-0.5, 0.5, 0.5, -0.5, -0.5];
area_H = polyarea(hrot_y, hrot_z);  % H-Rotor frontal area [m^2] (not used; A is used below)
domain_y = D_h*[-1.5, -1.5, 1.5, 1.5, -1.5];
domain_z = D_h*[-1.5, 1.5, 1.5, -1.5, -1.5];
domain = polyshape(domain_y, domain_z);
for i = 1:length(location)
    for j = 1:3
        for k = 1:length(y_window_h)
            mask = inpolygon(yq_h(:,:) - y_window_h(k), zq_h(:,:), hrot_y, hrot_z);  %This gives a mask that returns 1 if the point lies inside moving window
            U_masked = h(i,j).uq.*mask;  % To get the velocities that are only in the mask
%             U_masked(U_masked > U) = U;
            U_masked = U_masked./U;
            y = yq_h(1,:);
            z = zq_h(:,1);
            
            ap = trapz(y, trapz(z, U_masked.^3));  %All the 0 velocites would not contribute to the integration at all
            check_y = (hrot_y + y_window_h(k));
            check_z = hrot_z;
            check_polyshape = polyshape(check_y, check_z);
            check_intersection = intersect(domain, check_polyshape);
            check_area = area(check_intersection);
            if check_area < A
                ap = ap + A - check_area;
            end
            h(i,j).ap(k) = ap/A;
        end
    end
end

%% Plot Available Power

% 4 x 1 tiles (X/L = 1, 3, 5, 7): C_AP vs y_0/D. Solid = H-Rotor, dashed with x = X-Rotor;
% green/black/blue = pitch -10/0/+10 deg; grey dashed line = in-line HDT (y_0 = 0).
AvailablePowerFigure = figure('position',[0,50,800,900], 'renderer', 'painters'); % Always use Painters for EPS and PDF
tcl = tiledlayout(4,1, 'TileSpacing', 'tight');
tcl.Padding = 'compact';

% id = find(y_window_x == [0:0.25:1]);

ax1 = nexttile(tcl);
i = find(location == 1);
plot(y_window_h/D_h, h(i,1).ap, '-', 'color', colour.poster_green, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D_h, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D_h, h(i,3).ap, '-', 'color', colour.poster_blue, 'DisplayName', 'H - \beta = 10')

plot(y_window_x/D_x, x(i,1).ap, '--x', 'color', colour.poster_green, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = -10')
hold on
plot(y_window_x/D_x, x(i,2).ap, 'k--x', 'MarkerIndices', 1:5:length(y_window_x),  'DisplayName', 'X - \beta = 0')
plot(y_window_x/D_x, x(i,3).ap, '--x', 'color', colour.poster_blue, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = 10')

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
% xlabel('y_0/D')
ylabel(sprintf('$X/L$ = %g', location(i)), 'interpreter', 'latex')
xlim([-1, 1])
xticklabels("")
ylim([0, 1.2])
yticks([0:0.25:1])
grid on

legend('location', 'northoutside' ,'orientation', 'horizontal', 'NumColumns', 3)


ax2 = nexttile(tcl);
i = find(location == 3);
plot(y_window_h/D_h, h(i,1).ap, '-', 'color', colour.poster_green, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D_h, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D_h, h(i,3).ap, '-', 'color', colour.poster_blue, 'DisplayName', 'H - \beta = 10')

plot(y_window_x/D_x, x(i,1).ap, '--x', 'color', colour.poster_green, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = -10')
hold on
plot(y_window_x/D_x, x(i,2).ap, 'k--x', 'MarkerIndices', 1:5:length(y_window_x),  'DisplayName', 'X - \beta = 0')
plot(y_window_x/D_x, x(i,3).ap, '--x', 'color', colour.poster_blue, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = 10')

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
% xlabel('y_0/D')
ylabel(sprintf('$X/L$ = %g', location(i)), 'interpreter', 'latex')
xlim([-1, 1])
xticklabels("")
ylim([0, 1.2])
yticks([0:0.25:1])
grid on


ax3 = nexttile(tcl);
i = find(location == 5);
plot(y_window_h/D_h, h(i,1).ap, '-', 'color', colour.poster_green, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D_h, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D_h, h(i,3).ap, '-', 'color', colour.poster_blue, 'DisplayName', 'H - \beta = 10')

plot(y_window_x/D_x, x(i,1).ap, '--x', 'color', colour.poster_green, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = -10')
hold on
plot(y_window_x/D_x, x(i,2).ap, 'k--x', 'MarkerIndices', 1:5:length(y_window_x),  'DisplayName', 'X - \beta = 0')
plot(y_window_x/D_x, x(i,3).ap, '--x', 'color', colour.poster_blue, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = 10')

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
% xlabel('y_0/D')
ylabel(sprintf('$X/L$ = %g', location(i)), 'interpreter', 'latex')
xlim([-1, 1])
xticklabels("")
ylim([0, 1.2])
yticks([0:0.25:1])
grid on


ax4 = nexttile(tcl);
i = find(location == 7);
plot(y_window_h/D_h, h(i,1).ap, '-', 'color', colour.poster_green, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D_h, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D_h, h(i,3).ap, '-', 'color', colour.poster_blue, 'DisplayName', 'H - \beta = 10')

plot(y_window_x/D_x, x(i,1).ap, '--x', 'color', colour.poster_green, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = -10')
hold on
plot(y_window_x/D_x, x(i,2).ap, 'k--x', 'MarkerIndices', 1:5:length(y_window_x),  'DisplayName', 'X - \beta = 0')
plot(y_window_x/D_x, x(i,3).ap, '--x', 'color', colour.poster_blue, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = 10')

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
xlabel('$y_0/D$', 'interpreter', 'latex', 'fontsize', 12)
ylabel(sprintf('$X/L$ = %g', location(i)), 'interpreter', 'latex')
xlim([-1, 1])
ylim([0, 1.2])
yticks([0:0.25:1])
grid on

ylabel(tcl, 'Available Power', 'interpreter', 'latex', 'fontsize', 13)

set(ax1,'TickLabelInterpreter', 'latex')
set(ax2,'TickLabelInterpreter', 'latex')
set(ax3,'TickLabelInterpreter', 'latex')
set(ax4,'TickLabelInterpreter', 'latex')

% saveas(AvailablePowerFigure, 'figures/Available_Power', 'png');
exportgraphics(AvailablePowerFigure, 'figures_poster/Available_Power.emf');
% matlab2tikz(AvailablePowerFigure, 'figures_torque_2024/Available_Power.tex','ExternalData',false);