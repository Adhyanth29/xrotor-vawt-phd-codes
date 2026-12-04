% =====================================================================================================
% plot_ALM_windfarm.m
% PURPOSE: early / preliminary plotting script for the H-Rotor wind-farm ALM cases with UNIFORM inflow
% (no atmospheric boundary layer): three synchronous H-Rotors T1, T2, T3 in line at X/D = 0, 5, 10,
% cyclic lateral boundaries at Y = +-1.5D (= infinite neighbouring rows at 3D lateral spacing), blade
% pitch offsets beta = -10, 0, +10 deg, lambda = 4.5. Context: A. Giri Ajay, D. De Tavernier, 'Enhancing
% wake recovery in vertical-axis wind farms through blade pitching', J. Renewable Sustainable Energy 18,
% 033302 (2026), doi:10.1063/5.0315056 (JRSE 2026). The published figures use the sheared-inflow (ABL)
% cases and are produced by plot_ALM_windfarm_ABL.m and plot_ALM_windfarm_rotor_performance.m; the
% uniform-inflow results plotted here are not shown in the paper.
%
% STATUS / WARNING: this script was derived from the X- vs H-Rotor script of Giri Ajay & Simao Ferreira,
% Phys. Fluids 36, 127161 (2024) (plotting_ALM_X_vs_H.m). Only the first three plotting sections
% (streamwise velocity, vertical velocity and streamwise vorticity contours) work with the data loaded
% here. Every section from '%% Wake center' onwards is LEGACY code that uses X-Rotor variables
% (x, yq, zq, yq_x, zq_x, D_x, y_quiver_x, z_quiver_x, x_vertical, xq_vertical, yq_vertical,
% x_lower_pitch, H_h) that are NOT defined in this script, so those sections stop with an error unless
% the 2024 X-Rotor data are already in the workspace. NOTE: if run, those legacy sections export to
% figures_paper/ with the 2024 file names (avialable_power_hvsx.eps, hvsx_isometric_*.pdf) and would
% overwrite the Phys. Fluids 2024 figures.
%
% INPUTS (relative to this folder; created by create_data_structures_ALM_wind_farm_H_rotor.m from the
% ParaView CSV exports of the cases Improved_H_rotor_3xinf_5Dx3D_pitch<beta>):
%   data_structures_farm/h.mat : struct array h(i,j); i = cross-stream (YZ) plane index with
%       location(i) = X/D = 0..20 measured from T1, j = pitch index with pitch(j) = -10, 0, +10 deg.
%       Fields used here: uq, vq, wq = time-averaged velocity components u, v, w [m/s] interpolated on
%       the (yq_h, zq_h) grid; vortq = streamwise vorticity omega_x = dw/dy - dv/dz [1/s] (MATLAB curl
%       of the averaged v, w); v_quiver, w_quiver = v, w [m/s] on the coarse quiver grid.
%   data_structures_farm/yq_h.mat, zq_h.mat : meshgrid of lateral Y and vertical Z [m], -1.5D..1.5D,
%       spacing 0.005D, origin at the rotor centre (Y = Z = 0).
%   data_structures_farm/y_quiver_h.mat, z_quiver_h.mat : coarse meshgrid (spacing 0.125D) [m] for arrows.
%   colour.mat (struct 'colour', written by the create_data_structures_* scripts) and tud.mat (TU Delft
%       colour struct 'tud'; not created by any script in this folder).
% COORDINATES: X streamwise, Y lateral (Y > 0 windward, Y < 0 leeward), Z vertical. Lengths are
% normalised by D = 160 m and velocities by U_inf = 10 m/s.
% DEPENDENCIES: brewermap.m (colour maps); legacy sections also call create_HVAWT_3D.m, create_XROTOR_3D.m.
% OUTPUTS: on-screen figures only for the working sections (their saveas lines are commented out).
% HOW TO RUN: from this folder, section by section (Ctrl+Enter), after the data structures exist.
% =====================================================================================================
%% Code to plot the results of ALM for VAWT wakes X vs H - FULL SIZE ROTORS
clear all

%% Colour scheme
% Colour structs: colour (hex/RGB codes, colour.mat) and tud (TU Delft palette, tud.mat).
% Loading colour scheme
load colour
load tud
% Rest of the colours are loaded through brewermap.m

%% Loading the data set - true set
% Load the uniform-inflow farm data (struct h) and the interpolation grids; the commented lines
% would load the ABL (sheared-inflow) data set instead.

load data_structures_farm/h
% load data_structures_farm/h_abl
% load data_structures_farm/y_quiver_h_abl
% load data_structures_farm/yq_h_abl
% load data_structures_farm/z_quiver_h_abl
% load data_structures_farm/zq_h_abl
load data_structures_farm/y_quiver_h
load data_structures_farm/yq_h
load data_structures_farm/z_quiver_h
load data_structures_farm/zq_h


%% Variables
% Rotor geometry and operating point (Huang's 8 MW H-Rotor, JRSE 2026 Sec. II A).
D = 160;  % rotor diameter D [m]
AR = 1;  % aspect ratio AR = H/D [-]
H = AR*D;  % blade span = rotor height H [m]
A = H*D;  % rotor frontal (projected) area A = H*D [m^2]
L = sqrt(A);  % momentum length scale L = sqrt(A) [m] (= D here since AR = 1)
U = 10;  % reference / freestream velocity U_inf [m/s]
tsr = 4.5;   % tip-speed ratio lambda = omega*R/U_inf of T1 [-]; T2, T3 run at the same RPM

chord = 4;  % blade chord c [m]

location = 0:20;  % X/D of the sampled YZ planes, index i of h(i,j) [-]
pitch = -10:10:10;  % blade pitch offsets beta [deg], index j of h(i,j)

%% Streamwise velocity contour plots
% -----------------------------------------------------------------------------------------------
% Streamwise velocity u/U_inf on the YZ planes X/D = 2, 4 (behind T1), 7, 9 (behind T2), 12, 14
% (behind T3) for one pitch case j. Same plane selection as Fig. 2 of JRSE 2026, but for uniform
% inflow (not a paper figure). Overlays: rotor projected frontal area (dashed box, Y/D and Z/D within
% +-0.5 of the rotor centre), in-plane velocity vectors (v, w), and the iso-line u/U_inf = 0.95 used
% as a visual wake boundary.
% -----------------------------------------------------------------------------------------------

j = 2;  % pitch index: 1 -> beta = -10, 2 -> 0, 3 -> +10 deg
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];  % plane indices i of X/D = 2, 4, 7, 9, 12, 14

VelocityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(jet(9))
tcl = tiledlayout(2, 3, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];  % puts the two planes behind each turbine in one column
count = 0;
for i = spacing
    count = count + 1;
    nexttile(tileOrder(count))
    surf(yq_h/D, zq_h/D, h(i,j).uq/U, 'edgealpha', 0);  % u/U_inf; Y/D, Z/D measured from the rotor centre
    xlim([-1.5, 1.5])
    ylim([-0.7, 1.5])  % lower limit Z/D = -0.7, presumably the ground (rotor centre 110 m = 0.69D above it); not confirmed from the case files
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)  % rotor outline drawn at height 10 so it lies above the surface in view(2)
    % In-plane velocity vectors (v, w)/U_inf on the coarse grid (quiver auto-scaling factor 1.25).
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(size(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
    contour3(yq_h/D, zq_h/D, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)  % wake boundary: iso-line u/U_inf = 0.95
    
    xticks([-1.5:0.5:1.5])
    yticks([-0.7:0.35:1.5])
    title(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([0.2, 1.1])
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
caxis([0.2, 1.1])
% saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');

%% Vertical velocity contour plots
% -----------------------------------------------------------------------------------------------
% Vertical velocity w/U_inf on the same six YZ planes for pitch case j (colour range +-0.05).
% Not a paper figure.
% -----------------------------------------------------------------------------------------------

j = 2;
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];

VelocityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(jet(9))
tcl = tiledlayout(2, 3, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];
count = 0;
for i = spacing
    count = count + 1;
    nexttile(tileOrder(count))
    surf(yq_h/D, zq_h/D, h(i,j).wq/U, 'edgealpha', 0);  % w/U_inf
    xlim([-1.5, 1.5])
    ylim([-0.7, 1.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(size(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
    contour3(yq_h/D, zq_h/D, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([-0.7:0.35:1.5])
    title(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([-0.05, 0.05])
    daspect([1 1 1])
end

xlabel(tcl, 'Y/D [-]')
ylabel(tcl, 'Z/D [-]')

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
% colorbarpos=cbar.Position;
cbar.Layout.Tile = 'east';
ylabel(cbar,'Vertical velocity $W/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 14)
% set(cbar,'Position',colorbarpos);
caxis([-0.05, 0.05])
% saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');

%% Vorticity plot
% -----------------------------------------------------------------------------------------------
% Normalised streamwise vorticity omega_x D/U_inf on the same six YZ planes for pitch case j
% (j = 3 -> beta = +10 deg). Not a paper figure (the paper's Fig. 3 uses the ABL cases).
% -----------------------------------------------------------------------------------------------

j = 3;
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];

VorticityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))
tcl = tiledlayout(2, 3, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];
count = 0;
for i = spacing
    count = count + 1;
    nexttile(tileOrder(count))
    surf(yq_h/D, zq_h/D, h(i,j).vortq/U*D, 'edgealpha', 0);  % omega_x*D/U_inf [-]
    xlim([-1.5, 1.5])
    ylim([-0.7, 1.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(size(z_quiver_h(:,:))), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(size(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
    contour3(yq_h/D, zq_h/D, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([-0.7:0.35:1.5])
    title(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([-1.5, 1.5])
    daspect([1 1 1])
end

view(2)
xlabel(tcl, 'Y/D [-]')
ylabel(tcl, 'Z/D [-]')

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
% colorbarpos=cbar.Position;
cbar.Layout.Tile = 'east';
ylabel(cbar,'Vorticity[-]', 'interpreter', 'latex', 'FontSize', 14)
% set(cbar,'Position',colorbarpos);
caxis([-1.5, 1.5])

%% Wake center
% -----------------------------------------------------------------------------------------------
% LEGACY (X-Rotor, Phys. Fluids 2024) - errors here: x, yq, zq are not defined in this script.
% Wake-centre deflection by the centre-of-mass approach (Eq. 2 of JRSE 2026 / PoF 2024):
%   y_c = int y dU dy dz / int dU dy dz,  z_c = int z dU dy dz / int dU dy dz,  dU = U_inf - u,
% with negative dU clipped to 0, made relative to the centroid of the X-Rotor projected area.
% The farm version is calculate_wake_center.m, called from plot_ALM_windfarm_ABL.m.
% -----------------------------------------------------------------------------------------------
%Calculating centroid of X-Rotor as the Z direction of wake center would be
%offset
% Vertices of the X-Rotor projected area normalised by its tip diameter D_x (two stacked trapezoids):
% root radius 25 m = D_x/6, upper blades 100 m (= D_x/1.5) coned 30 deg, lower blades about
% 0.65*D_x/1.5 coned 50 deg; the polygon centroid is the reference for the wake centre.
y1 = [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5];
z1 = [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50)];
polyin = polyshape(y1, z1);
[y_centroid, z_centroid] = centroid(polyin);

for i = 1:4
    for j = 1:3
       
        %X-ROTOR
        U_delta = U - x(i,j).uq;  % velocity deficit dU = U_inf - u [m/s]
        U_delta(U_delta < 0) = 0;  % speed-up regions (u > U_inf) do not count
        %Lateral deflection
        num = trapz(-yq(1,:), trapz(-zq(:,1), -yq.*U_delta));
        den = trapz(-yq(1,:), trapz(-zq(:,1), U_delta));
        x(i,j).wake_center_y = num/den - y_centroid*D;
        
        %Vertical deflection
        num = trapz(-yq(1,:), trapz(-zq(:,1), -zq.*U_delta));
        den = trapz(-yq(1,:), trapz(-zq(:,1), U_delta));
        x(i,j).wake_center_z = num/den - z_centroid*D;
    end
end

%% Plots for the wake center shift
% LEGACY (X-Rotor, PoF 2024): y_c/D and z_c/D of the X-Rotor wake vs X/D; errors here (x undefined).

figure(1)
for i = 1:4
    plot(x(i,1).X(1)/D, x(i,1).wake_center_y/D, '-x', 'color', 'r', 'DisplayName', 'X - \beta = -10')
    hold on
    plot(x(i,2).X(1)/D, x(i,2).wake_center_y/D, '-x', 'color', 'k', 'DisplayName', 'X - \beta = 0')
    plot(x(i,3).X(1)/D, x(i,3).wake_center_y/D, '-x', 'color', 'b', 'DisplayName', 'X - \beta = 10')
    if i == 1
        L = legend;
        L.AutoUpdate = 'off';
    end

end

xlim([0, 8])
ylim([-0.2, 1])
xlabel('X/D [-]')
ylabel('Lateral deflection y_c/D [-]')


figure(2)
for i = 1:4
    plot(x(i,1).X(1)/D, x(i,1).wake_center_z/D, '-x', 'color', 'r', 'DisplayName', 'X - \beta = -10')
    hold on
    plot(x(i,2).X(1)/D, x(i,2).wake_center_z/D, '-x', 'color', 'k', 'DisplayName', 'X - \beta = 0')
    plot(x(i,3).X(1)/D, x(i,3).wake_center_z/D, '-x', 'color', 'b', 'DisplayName', 'X - \beta = 10')
    if i == 1
        L = legend;
        L.AutoUpdate = 'off';
    end
end

xlim([0, 8])
ylim([-0.2, 0.4])
xlabel('X/D [-]')
ylabel('Vertical deflection z_c/D [-]')

%% Streamwise momentum budget
% -----------------------------------------------------------------------------------------------
% LEGACY (X-Rotor, PoF 2024) - errors here (x, yq, zq undefined). Central-difference gradients
% du/dy and du/dz [1/s] on the YZ grid for the streamwise momentum budget (advection terms).
% -----------------------------------------------------------------------------------------------
for i = 1:4
    for j = 1:3
        x(i,j).u_y = zeros(length(yq));
        x(i,j).u_z = zeros(length(yq));
        for k = 2:length(yq(1,:))-1
            x(i,j).u_y(:,k) = (x(i,j).uq(:,k + 1) - x(i,j).uq(:,k-1))./(yq(:,k+1)-yq(:,k-1));  % du/dy [1/s], central difference
            
            x(i,j).u_z(k,:) = (x(i,j).uq(k + 1,:) - x(i,j).uq(k-1,:))./(zq(k + 1,:)-zq(k-1,:));  % du/dz [1/s], central difference
        end
    end
end

%% Plots for momentum budgets
% LEGACY (PoF 2024): contours of the lateral advection term v du/dy and the vertical term,
% both normalised by U_inf^2/D, for one X-Rotor case (i = 2, j = 3).

LateralMomentumContour = figure('renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))

i = 2;
j = 3;

surf(yq/D, zq/D, (x(i,j).vq.*x(i,j).u_y)*D/U^2, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on
plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], 'k')   
contour3(yq/D, zq/D, x(i,j).uq/U, [1 1], '--', 'color', colour.pastel_green, 'LineWidth',1)
% quiver3(y_quiver/D, z_quiver/D, 10*ones(length(z_quiver)), -x(i,j).v_quiver/U, -x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', grey)
xlabel('Y/D [-]')
% ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([])
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([-0.3, 0.3])

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'$-\bar{v}(\partial{\bar{u}}/{\partial{y}})^*$', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([-0.3, 0.3])


VerticalMomentumContour = figure('renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))


% NOTE: the vertical-advection plot multiplies du/dz by vq (lateral velocity), although the
% colour-bar label reads w du/dz. Legacy code, kept unchanged.
surf(yq/D, zq/D, (x(i,j).vq.*x(i,j).u_z)*D/U^2, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on
plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], 'k')   
contour3(yq/D, zq/D, x(i,j).uq/U, [1 1], '--', 'color', colour.pastel_green, 'LineWidth',1)
% quiver3(y_quiver/D, z_quiver/D, 10*ones(length(z_quiver)), -x(i,j).v_quiver/U, -x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', grey)
xlabel('Y/D [-]')
% ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([])
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([-0.3, 0.3])

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'$-\bar{w}(\partial{\bar{u}}/{\partial{z}})^*$', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([-0.3, 0.3])

%% Available Power
% -----------------------------------------------------------------------------------------------
% LEGACY (PoF 2024) - errors here (yq_x, D_x, x undefined). Available power of a hypothetical
% downstream turbine (HDT), Eq. (3): C_AP(y0) = (1/A) int_S (u/U_inf)^3 dy dz over the frontal
% area S of an HDT (X-Rotor polygon or H-Rotor rectangle) shifted laterally by y0 in 5 m steps.
% The part of the window outside the sampled domain (+-1.5D) is counted as undisturbed flow
% ((u/U_inf)^3 = 1 per unit area). The farm version is calculate_available_power.m.
% -----------------------------------------------------------------------------------------------
% The moving window has specific coordinates of integration for the X-Rotor 
y_window_x = min(-yq_x(1,:)):5:max(-yq_x(1,:));  % lateral HDT offsets y0 [m], 5 m steps

%The moving window for the X-turbine 
xrot_y = D_x*[-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6];
xrot_z = D_x*[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0];
area_X = polyarea(xrot_y, xrot_z);  % projected area of the X-Rotor [m^2]
domain_y = D_x*[-1.5, -1.5, 1.5, 1.5, -1.5];  % sampled domain outline Y in +-1.5D [m]
domain_z = D_x*[-1.5, 1.5, 1.5, -1.5, -1.5];
domain = polyshape(domain_y, domain_z);
for i = find(location == 1):2:find(location == 7)
    for j = 1:3
        for k = 1:length(y_window_x)
            mask = inpolygon(-yq_x(:,:) - y_window_x(k), -zq_x(:,:), xrot_y, xrot_z);  %This gives a mask that returns 1 if the point lies inside moving window
            U_masked = x(i,j).uq.*mask;  % To get the velocities that are only in the mask
%             U_masked(U_masked > U) = U;
            U_masked = U_masked./U;
            y = -yq_x(1,:);
            z = -zq_x(:,1);
            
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

% H-Rotor part of the legacy C_AP calculation (uses the farm data h, but compares the window with
% the variable A; the comment 'X-turbine' below refers to the H-Rotor rectangle).
% The moving window has specific coordinates of integration H-VAWT
y_window_h = min(-yq_h(1,:)):5:max(-yq_h(1,:));  % lateral HDT offsets y0 [m], 5 m steps

%The moving window for the X-turbine 
hrot_y = D*[-0.5, -0.5, 0.5, 0.5, -0.5];  % H-Rotor frontal area rectangle, lateral corners [m]
hrot_z = D*AR*[-0.5, 0.5, 0.5, -0.5, -0.5];  % vertical corners [m] (rotor centre at Z = 0)
area_H = polyarea(hrot_y, hrot_z);  % rectangle area = A [m^2] (not used further)
domain_y = D*[-1.5, -1.5, 1.5, 1.5, -1.5];  % sampled domain outline, Y [m]
domain_z = D*[-1.5, 1.5, 1.5, -1.5, -1.5];  % sampled domain outline, Z [m]
domain = polyshape(domain_y, domain_z);
for i = find(location == 1):2:find(location == 7)
    for j = 1:3
        for k = 1:length(y_window_h)
            mask = inpolygon(-yq_h(:,:) - y_window_h(k), -zq_h(:,:), hrot_y, hrot_z);  %This gives a mask that returns 1 if the point lies inside moving window
            U_masked = h(i,j).uq.*mask;  % To get the velocities that are only in the mask
%             U_masked(U_masked > U) = U;
            U_masked = U_masked./U;
            y = -yq_h(1,:);
            z = -zq_h(:,1);
            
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
% LEGACY (PoF 2024): C_AP vs lateral offset y0/D for H and X rotors at four X/L stations; exports
% figures_paper/avialable_power_hvsx.eps (the 2024 file name).

AvailablePowerFigure = figure('position',[0,50,800,900], 'renderer', 'OpenGL');
tcl = tiledlayout(4,1, 'TileSpacing', 'tight');
tcl.Padding = 'compact';

% id = find(y_window_x == [0:0.25:1]);

ax1 = nexttile(tcl);
i = find(location == 1);
plot(y_window_h/D, h(i,1).ap, '-', 'color', colour.orange, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D, h(i,3).ap, '-', 'color', colour.cyan, 'DisplayName', 'H - \beta = 10')

plot(y_window_x/D_x, x(i,1).ap, '--x', 'color', colour.orange, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = -10')
hold on
plot(y_window_x/D_x, x(i,2).ap, 'k--x', 'MarkerIndices', 1:5:length(y_window_x),  'DisplayName', 'X - \beta = 0')
plot(y_window_x/D_x, x(i,3).ap, '--x', 'color', colour.cyan, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = 10')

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
plot(y_window_h/D, h(i,1).ap, '-', 'color', colour.orange, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D, h(i,3).ap, '-', 'color', colour.cyan, 'DisplayName', 'H - \beta = 10')

plot(y_window_x/D_x, x(i,1).ap, '--x', 'color', colour.orange, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = -10')
hold on
plot(y_window_x/D_x, x(i,2).ap, 'k--x', 'MarkerIndices', 1:5:length(y_window_x),  'DisplayName', 'X - \beta = 0')
plot(y_window_x/D_x, x(i,3).ap, '--x', 'color', colour.cyan, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = 10')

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
plot(y_window_h/D, h(i,1).ap, '-', 'color', colour.orange, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D, h(i,3).ap, '-', 'color', colour.cyan, 'DisplayName', 'H - \beta = 10')

plot(y_window_x/D_x, x(i,1).ap, '--x', 'color', colour.orange, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = -10')
hold on
plot(y_window_x/D_x, x(i,2).ap, 'k--x', 'MarkerIndices', 1:5:length(y_window_x),  'DisplayName', 'X - \beta = 0')
plot(y_window_x/D_x, x(i,3).ap, '--x', 'color', colour.cyan, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = 10')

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
plot(y_window_h/D, h(i,1).ap, '-', 'color', colour.orange, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D, h(i,3).ap, '-', 'color', colour.cyan, 'DisplayName', 'H - \beta = 10')

plot(y_window_x/D_x, x(i,1).ap, '--x', 'color', colour.orange, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = -10')
hold on
plot(y_window_x/D_x, x(i,2).ap, 'k--x', 'MarkerIndices', 1:5:length(y_window_x),  'DisplayName', 'X - \beta = 0')
plot(y_window_x/D_x, x(i,3).ap, '--x', 'color', colour.cyan, 'MarkerIndices', 1:5:length(y_window_x), 'DisplayName', 'X - \beta = 10')

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
xlabel('$y_0/D$', 'interpreter', 'latex', 'fontsize', 12)
ylabel(sprintf('$X/L$ = %g', location(i)), 'interpreter', 'latex')
xlim([-1, 1])
ylim([0, 1.2])
yticks([0:0.25:1])
grid on

ylabel(tcl, '$u^3/U_{\infty}^3$', 'interpreter', 'latex', 'fontsize', 13)

set(ax1,'TickLabelInterpreter', 'latex')
set(ax2,'TickLabelInterpreter', 'latex')
set(ax3,'TickLabelInterpreter', 'latex')
set(ax4,'TickLabelInterpreter', 'latex')

% saveas(AvailablePowerFigure, 'figures/Available_Power', 'png');
% saveas(AvailablePowerFigure, 'figures_torque_2024/Available_Power.eps', 'epsc');
% matlab2tikz(AvailablePowerFigure, 'figures_torque_2024/Available_Power.tex','ExternalData',false);
exportgraphics(AvailablePowerFigure, sprintf('figures_paper/avialable_power_hvsx.eps'));

%% Vertical momentum influx
% LEGACY (PoF 2024) - errors here (xq_vertical, x_vertical undefined): vertical momentum flux
% -w u/U_inf^2 on horizontal XY planes for the X-Rotor, with the rotor drawn as a circle of
% radius 0.5D (top view).

MomentumInfluxFigure = figure('position',[0,0,1000,800], 'renderer', 'OpenGL');
tcl = tiledlayout(3,1,'TileSpacing', 'tight');
colormap(brewermap(24,'-RdBu'))

center_x = 0;
center_y = 0;
center_z = 10;
radius = 0.5;
theta = linspace(0, 2*pi, 100);
circle_x = radius * cos(theta) + center_x;
circle_y = radius * sin(theta) + center_y;
circle_z = ones(length(theta)).*center_z;
circle_z = circle_z(1,:);


nexttile(tcl)
j = 1;
surf(xq_vertical/D, -yq_vertical/D, -x_vertical(j).wq/U.*x_vertical(j).uq/U, 'edgealpha', 0)
hold on
plot3(circle_x, circle_y, circle_z, 'k')   
ylabel(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
xlim([-1.5, 10])
xticks([])
ylim([-1.5, 1.5])
view(2)
caxis([-0.2, 0.2])
% box on
% boxColor = [0, 0, 0];  % RGB color for the box (black in this case)
% lineWidth = 1.5;         % Line width for the box
% set(gca, 'XColor', boxColor, 'YColor', boxColor, 'ZColor', boxColor);
% set(gca, 'LineWidth', lineWidth);

cbar = colorbar('northoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Vertical momentum flux $-w u/U_{\infty}^2$', 'interpreter', 'latex', 'FontSize', 14)
caxis([-0.2, 0.2])

nexttile(tcl)
j = 2;
surf(xq_vertical/D, -yq_vertical/D, -x_vertical(j).wq/U.*x_vertical(j).uq/U, 'edgealpha', 0)
hold on
plot3(circle_x, circle_y, circle_z, 'k')   
ylabel(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
xlim([-1.5, 10])
xticks([])
ylim([-1.5, 1.5])
view(2)
caxis([-0.2, 0.2])
% box on
% boxColor = [0, 0, 0];  % RGB color for the box (black in this case)
% lineWidth = 1.5;         % Line width for the box
% set(gca, 'XColor', boxColor, 'YColor', boxColor, 'ZColor', boxColor);
% set(gca, 'LineWidth', lineWidth);

nexttile(tcl)
j = 3;
surf(xq_vertical/D, -yq_vertical/D, -x_vertical(j).wq/U.*x_vertical(j).uq/U, 'edgealpha', 0)
hold on
plot3(circle_x, circle_y, circle_z, 'k')   
xlabel('X/D')
ylabel(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
xlim([-1.5, 10])
ylim([-1.5, 1.5])
view(2)
caxis([-0.2, 0.2])
% box on
% boxColor = [0, 0, 0];  % RGB color for the box (black in this case)
% lineWidth = 1.5;         % Line width for the box
% set(gca, 'XColor', boxColor, 'YColor', boxColor, 'ZColor', boxColor);
% set(gca, 'LineWidth', lineWidth);
ylabel(tcl, 'Y/D')
saveas(MomentumInfluxFigure, 'figures/Momentum_flux', 'png');


%% Streamwise velocity contour plots -- conference plots
% LEGACY (TORQUE 2024 conference figures, H vs X): u/U_inf and omega_x D/U_inf contours side by
% side for each pitch case; errors here (X-Rotor variables undefined).

for j = 1:3

    Pitch_contours_velocity_vorticity = figure('position',[200,-10,1080,1080],'renderer','OpenGL');


    tcl = tiledlayout(4,4,'TileSpacing', 'compact');

    for i = 2:2:8

        ax1 = nexttile(tcl);
        surf(yq_h/D, zq_h/D, h(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.3, 1.3])
        ylim([-1.3, 1.3])
        hold on

        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',1.5)
        quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(length(z_quiver_h)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D, zq_h/D, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)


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
        caxis([0.2, 1.1])
        colormap(ax1, jet(9))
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
        caxis([0.2, 1.1])
        if location(i) == 1
            title('X-Rotor', 'interpreter', 'latex', 'fontsize', 12)
        end

        colormap(ax2, jet(9))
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
            caxis([0.2, 1.1])
        end
        set(gca, 'FontSize', 12')

        
        ax3 = nexttile(tcl);
        surf(yq_h/D, zq_h/D, -h(i,j).vortq/U*D, 'edgealpha', 0);
        xlim([-1.3, 1.3])
        ylim([-1.3, 1.3])
        hold on

        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',1.5)
        quiver3(y_quiver_h/D, z_quiver_h/D, 10*ones(length(z_quiver_h)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)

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
    % saveas(Pitch_contours_velocity_vorticity, sprintf('figures_torque_2024/vel_vort_contour_pitch_%g', pitch(j)), 'png');
%     matlab2tikz(sprintf('figures_torque_2024/vel_vort_contour_pitch_%g.tex', pitch(j)));
end

%% Testing the case of X-rotor with lower pitch as well - velocity
% LEGACY (PoF 2024 check of an X-Rotor with only the lower blades pitched): velocity contours;
% errors here (x, x_lower_pitch undefined).

i = 1;
j = 3;

VelocityContour = figure('position',[200,200,1500,450],'renderer','OpenGL');
colormap(jet(9))

subplot(1,3,1)

surf(-yq_h/D, -zq_h/D, h(i,j).uq/U, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
quiver3(-y_quiver_h/D, -z_quiver_h/D, 10*ones(length(z_quiver_h)), -h(i,j).v_quiver/U, -h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
contour3(-yq_h/D, -zq_h/D, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([0.2, 1.1])


subplot(1,3,2)

surf(-yq_x/D_x, -zq_x/D_x, x(i,j).uq/U, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
quiver3(-y_quiver_x/D_x, -z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', colour.grey)
contour3(-yq_x/D_x, -zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([0.2, 1.1])


subplot(1,3,3)

surf(-yq_x/D_x, -zq_x/D_x, x_lower_pitch(i).uq/U, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
quiver3(-y_quiver_x/D_x, -z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_lower_pitch(i).v_quiver/U, x_lower_pitch(i).w_quiver/U, 10*zeros(length(x_lower_pitch(i).v_quiver)), 1.25, 'color', colour.grey)
contour3(-yq_x/D_x, -zq_x/D_x, x_lower_pitch(i).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([0.2, 1.1])

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(3)=colorbarpos(3)*3.75;
colorbarpos(1) = 0.93;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Streamwise velocity $U/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([0.2, 1.1])
% saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');

%% Testing the case of X-rotor with lower pitch as well - vorticity
% LEGACY: as above, streamwise vorticity.

i = 2;
j = 3;

VorticityContour = figure('position',[200,200,1500,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))

subplot(1,3,1)
surf(-yq_h/D, -zq_h/D, -h(i,j).vortq/U*D, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
quiver3(-y_quiver_h/D, -z_quiver_h/D, 10*ones(length(z_quiver_h)), -h(i,j).v_quiver/U, -h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
caxis([-2, 2])
view(2)

subplot(1,3,2)
surf(-yq_x/D_x, -zq_x/D_x, x(i,j).vortq/U*D_x, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
quiver3(-y_quiver_x/D_x, -z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', colour.grey)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([-2, 2])

subplot(1,3,3)
surf(-yq_x/D_x, -zq_x/D_x, x_lower_pitch(i).vortq/U*D_x, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
quiver3(-y_quiver_x/D_x, -z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x_lower_pitch(i).v_quiver/U, x_lower_pitch(i).w_quiver/U, 10*zeros(length(x_lower_pitch(i).v_quiver)), 1.25, 'color', colour.grey)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([-2, 2])

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
colorbarpos(1) = 0.93;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Vorticity[-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([-2, 2])

%% Isometric plots- velocity contours
% LEGACY (PoF 2024 isometric figures, H vs X): u/U_inf on YZ planes X/D = 1..10 in 3D view, with
% u/U_inf > 1 blanked; errors here (H_h, D_x, x undefined); would export
% figures_paper/hvsx_isometric_vel_contour_pitch<beta>.pdf.

for j = 1:3
tower_height = 150;
tower_diameter = 5;

IsometricVelocityContour = figure('renderer','OpenGL');
tcl = tiledlayout(2,1,'tilespacing','none');
a = 9;
cmp = jet(a);
colormap(cmp)
h_rotor = create_HVAWT_3D(tower_height, tower_diameter, D, 0, "NACA0018.xlsx", chord, H_h, pitch(j));
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D_x, 50, 0, "NACA0018.xlsx", [10,5], [14,7], [0.25,0.5], 100, 62.5, 0, 30, 50);

%H-Rotor
nexttile(tcl)
surf(h_rotor.tower.x/D,h_rotor.tower.y/D,h_rotor.tower.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(h_rotor.strut1.x/D,h_rotor.strut1.y/D,h_rotor.strut1.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
surf(h_rotor.strut2.x/D,h_rotor.strut2.y/D,h_rotor.strut2.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
surf(h_rotor.strut3.x/D,h_rotor.strut3.y/D,h_rotor.strut3.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
surf(h_rotor.strut4.x/D,h_rotor.strut4.y/D,h_rotor.strut4.z/D - tower_height/D + H_h/4/D,'FaceColor','k')

surf(h_rotor.blade1.x/D,h_rotor.blade1.y/D,h_rotor.blade1.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
surf(h_rotor.blade2.x/D,h_rotor.blade2.y/D,h_rotor.blade2.z/D - tower_height/D + H_h/4/D,'FaceColor','k')

for i = find(location == 1):find(location == 10)
    norm_vel = h(i,j).uq/U;
    norm_vel(norm_vel>1) = nan;
    surf(ones(length(yq_h)).*location(i), yq_h/D, zq_h/D, norm_vel, 'edgealpha', 0);
    ylim([-1.25,1.25])
    zlim([-1,1])
    plot3([location(i), location(i), location(i), location(i), location(i)],[-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], '--k', 'LineWidth',1.25)
    % quiver3(ones(length(y_quiver_h)).*location(i),y_quiver_h/D, z_quiver_h/D, zeros(length(h(i,j).v_quiver/U)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    contour3(0.1+ones(length(yq_h)).*location(i), yq_h/D, zq_h/D, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end
% xlabel('X/D [-]')
% ylabel('Y/D [-]')
zlabel('Z/D [-]')
xticklabels("")
yticklabels("")
xticks([-1:1:10])
yticks([-1:1:1])
zticks([-1:1:1])
caxis([0.2, 1.1])
grid on
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);


%X-Rotor tile
nexttile(tcl)
surf(x_rotor.tower.x/D_x,x_rotor.tower.y/D_x,x_rotor.tower.z/D_x - tower_height/D_x,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(x_rotor.strut1.x/D_x,x_rotor.strut1.y/D_x,x_rotor.strut1.z/D_x - tower_height/D_x,'FaceColor','k')
surf(x_rotor.strut2.x/D_x,x_rotor.strut2.y/D_x,x_rotor.strut2.z/D_x - tower_height/D_x,'FaceColor','k')

surf(x_rotor.blade1.x/D_x,x_rotor.blade1.y/D_x,x_rotor.blade1.z/D_x - tower_height/D_x,'FaceColor','k')
surf(x_rotor.blade2.x/D_x,x_rotor.blade2.y/D_x,x_rotor.blade2.z/D_x - tower_height/D_x,'FaceColor','k')
surf(x_rotor.blade3.x/D_x,x_rotor.blade3.y/D_x,x_rotor.blade3.z/D_x - tower_height/D_x,'FaceColor','k')
surf(x_rotor.blade4.x/D_x,x_rotor.blade4.y/D_x,x_rotor.blade4.z/D_x - tower_height/D_x,'FaceColor','k')

for i = find(location == 1):find(location == 10)
    norm_vel = x(i,j).uq/U;
    norm_vel(norm_vel>1) = nan;
    surf(ones(length(yq_h)).*location(i), yq_x/D_x, zq_x/D_x, norm_vel, 'edgealpha', 0);
    ylim([-1.25,1.25])
    zlim([-1,1])
    hold on
    
    plot3([location(i), location(i), location(i), location(i), location(i), location(i), location(i)], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end

xlabel('X/L [-]')
ylabel('Y/D [-]')
zlabel('Z/D [-]')
xticks(location)
yticks([-1:1:1])
zticks([-1:1:1])
% title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
caxis([0.2, 1.1])
grid on
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);

cx = caxis;
cbar = colorbar('eastoutside');
index = round(1 + (a-1)/diff(cx)*(1.1 - cx(1)));
cmp(index:end,:) = 1;
colormap(cmp)
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(3)=colorbarpos(3)*3.75;
colorbarpos(1) = 0.885;
colorbarpos(2) = 0.275;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 11)
set(cbar,'Position',colorbarpos);
caxis([0.2, 1.1])

exportgraphics(IsometricVelocityContour, sprintf('figures_paper/hvsx_isometric_vel_contour_pitch%g.pdf',pitch(j)), 'Resolution', 400);
end
%% Isometric plots- vorticity contours
% LEGACY (PoF 2024 isometric figures): omega_x D/U_inf with |omega_x D/U_inf| < 0.025 blanked;
% errors here (H_h, D_x, x undefined); would export figures_paper/hvsx_isometric_vort_contour_*.pdf.

for j = 1:3
tower_height = 150;
tower_diameter = 5;

IsometricVorticityContour = figure('renderer','OpenGL');
tcl = tiledlayout(2,1,'tilespacing','none');
colormap(brewermap(11,'-RdBu'))
h_rotor = create_HVAWT_3D(tower_height, tower_diameter, D, 0, "NACA0018.xlsx", chord, H_h, pitch(j));
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D_x, 50, 0, "NACA0018.xlsx", [10,5], [14,7], [0.25,0.5], 100, 62.5, 0, 30, 50);

%H-Rotor
nexttile(tcl)
surf(h_rotor.tower.x/D,h_rotor.tower.y/D,h_rotor.tower.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(h_rotor.strut1.x/D,h_rotor.strut1.y/D,h_rotor.strut1.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
surf(h_rotor.strut2.x/D,h_rotor.strut2.y/D,h_rotor.strut2.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
surf(h_rotor.strut3.x/D,h_rotor.strut3.y/D,h_rotor.strut3.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
surf(h_rotor.strut4.x/D,h_rotor.strut4.y/D,h_rotor.strut4.z/D - tower_height/D + H_h/4/D,'FaceColor','k')

surf(h_rotor.blade1.x/D,h_rotor.blade1.y/D,h_rotor.blade1.z/D - tower_height/D + H_h/4/D,'FaceColor','k')
surf(h_rotor.blade2.x/D,h_rotor.blade2.y/D,h_rotor.blade2.z/D - tower_height/D + H_h/4/D,'FaceColor','k')

for i = find(location == 1):find(location == 10)
    norm_vort = h(i,j).vortq/U*D;
    norm_vort(norm_vort > -0.025 & norm_vort < 0.025) = nan;
    surf(ones(length(yq_h)).*location(i), yq_h/D, zq_h/D, norm_vort, 'edgealpha', 0);
    ylim([-1.25,1.25])
    zlim([-1,1])
    plot3([location(i), location(i), location(i), location(i), location(i)],[-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], '--k', 'LineWidth',1.25)
    % quiver3(ones(length(y_quiver_h)).*location(i),y_quiver_h/D, z_quiver_h/D, zeros(length(h(i,j).v_quiver/U)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    contour3(0.1+ones(length(yq_h)).*location(i), yq_h/D, zq_h/D, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
end
% xlabel('X/D [-]')
% ylabel('Y/D [-]')
zlabel('Z/D [-]')
xticklabels("")
yticklabels("")
xticks([-1:1:10])
yticks([-1:1:1])
zticks([-1:1:1])
caxis([-0.5, 0.5])
grid on
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);


%X-Rotor tile
nexttile(tcl)
surf(x_rotor.tower.x/D_x,x_rotor.tower.y/D_x,x_rotor.tower.z/D_x - tower_height/D_x,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(x_rotor.strut1.x/D_x,x_rotor.strut1.y/D_x,x_rotor.strut1.z/D_x - tower_height/D_x,'FaceColor','k')
surf(x_rotor.strut2.x/D_x,x_rotor.strut2.y/D_x,x_rotor.strut2.z/D_x - tower_height/D_x,'FaceColor','k')

surf(x_rotor.blade1.x/D_x,x_rotor.blade1.y/D_x,x_rotor.blade1.z/D_x - tower_height/D_x,'FaceColor','k')
surf(x_rotor.blade2.x/D_x,x_rotor.blade2.y/D_x,x_rotor.blade2.z/D_x - tower_height/D_x,'FaceColor','k')
surf(x_rotor.blade3.x/D_x,x_rotor.blade3.y/D_x,x_rotor.blade3.z/D_x - tower_height/D_x,'FaceColor','k')
surf(x_rotor.blade4.x/D_x,x_rotor.blade4.y/D_x,x_rotor.blade4.z/D_x - tower_height/D_x,'FaceColor','k')

for i = find(location == 1):find(location == 10)
    norm_vort = x(i,j).vortq/U*D_x;
    norm_vort(norm_vort > -0.025 & norm_vort < 0.025) = nan;
    surf(ones(length(yq_h)).*location(i), yq_x/D_x, zq_x/D_x, norm_vort, 'edgealpha', 0);
    ylim([-1.25,1.25])
    zlim([-1,1])
    hold on
    
    plot3([location(i), location(i), location(i), location(i), location(i), location(i), location(i)], [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], '--k', 'LineWidth',1.25)   
    % quiver3(ones(length(y_quiver_x)).*location(i), y_quiver_x/D_x, z_quiver_x/D_x, zeros(length(x(i,j).v_quiver/U)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    contour3(0.1+ones(length(yq_x)).*location(i), yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
end

xlabel('X/L [-]')
ylabel('Y/D [-]')
zlabel('Z/D [-]')
xticks(location)
yticks([-1:1:1])
zticks([-1:1:1])
% title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
caxis([-0.5, 0.5])
grid on
%setting view
v = [3.5 -5 2];
[caz,cel] = view(v);

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
colorbarpos(1) = 0.885;
colorbarpos(2) = 0.275;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'$\overline{\omega}_x D/U_{\infty}$[-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([-0.5, 0.5])

exportgraphics(IsometricVorticityContour, sprintf('figures_paper/hvsx_isometric_vort_contour_pitch%g.pdf',pitch(j)), 'Resolution', 400);
end