% plotting_ALM_X_vs_H.m - main plotting script for the full-scale H-Rotor vs X-Rotor ALM (turbinesFoam) wake
% comparison with fixed blade pitch offsets beta = -10/0/+10 deg. In the data set loaded here (Phys. Fluids 2024) the
% X-Rotor upper AND lower blades are pitched (folders P<b>_lowerP<b>); TORQUE 2024 pitched the upper blades only.
% Related to: A. Giri Ajay & C. Simao Ferreira, Phys. Fluids 36, 127161 (2024) and the earlier TORQUE 2024 paper
% 'Numerical study on wake recovery of vertical-axis wind turbines through fixed blade pitch offsets: H vs X rotors' (J. Phys. Conf. Ser. 2767, 072010).
% Evidence for the mapping: commented-out exports to figures_torque_2024/ (Available_Power, vel_vort_contour_pitch_*),
% case parameters of both papers' Table 1/I, and figure content agreeing with the captions. The active exports go to
% a generic folder figures_paper/, which does not name the paper; blocks without an export are exploratory.
%   - 'Available Power' block -> figures_paper/avialable_power_hvsx.eps: C_AP vs y_0/D at X/L = 1, 3, 5, 7
%     (style of TORQUE 2024 Fig. 6, whose export lines are commented out; same quantity as Phys. Fluids 2024 Fig. 9,
%     which uses square/circle markers: Fig. 9 and Table III are produced by plotting_ALM_full_lower_pitched.m
%     with calculate_available_power.m, on the un-negated grid and with u capped at U_inf. The Fig. 9 caption says
%     X/D, the planes are X/L).
%   - 'conference plots' block: 4 x 4 panels of u/U_inf and omega_x D/U_inf per pitch (layout of TORQUE 2024 Figs. 3-5;
%     exports commented out).
%     The published TORQUE figures show X/D = 1, 3, 5, 7 planes of the upper-pitch-only cases, i.e. an earlier
%     data set than the one loaded here.
%   - 'Isometric plots' blocks -> figures_paper/hvsx_isometric_vel_contour_pitch<beta>.pdf and
%     ..._vort_contour_pitch<beta>.pdf: content agrees with the caption of Phys. Fluids 2024 Fig. 6 (u/U_inf,
%     isometric, X/L planes, Y and Z by D, values >= U_inf hidden) and,
%     most likely, Fig. 5 (omega_x D/U_inf).
% Inputs : data_structures_comparison/h.mat, x.mat - struct arrays h(i,j), x(i,j) with i = plane index into
%          location = 0:10 (planes X/L = 0..10, L = sqrt(A); files *_xL_<n>.csv) and j = pitch index (-10, 0, +10 deg);
%          fields uq, vq, wq [m/s], vortq [1/s] on the yq/zq grid, v_quiver, w_quiver on the coarse grid, X [m];
%          grids yq_x, zq_x, y_quiver_x, z_quiver_x, yq_h, zq_h, y_quiver_h, z_quiver_h [m] (|Y|,|Z| <= 1.5D of each
%          rotor). All written by create_data_structures_XvH_full.m from the cases
%          X_rotor_full/XRotor_new_P<b>_lowerP<b>_epsilon2_turb_refined_corrected (X-Rotor, eps/Delta = 2, D/40) and
%          H_rotor_full/P<b>_full_new_epsilon5_turb_refined (H-Rotor, eps/Delta = 5, D/40). Also colour.mat, tud.mat,
%          brewermap.m, create_HVAWT_3D.m, create_XROTOR_3D.m and NACA0018.xlsx (3D rotor sketches).
% Coordinates: rotors centred at Y = Z = 0 (X-Rotor: Z = 0 at the blade root / cross-beam); Y, Z normalised by the
% diameter of each rotor. Several blocks negate Y and Z (-yq, -zq) and/or the in-plane velocities and vorticity
% before plotting; the reason (mapping of the simulation frame to the paper convention Y > 0 windward) is not
% stated in the code - check against the paper figures before reuse.
% The blocks that export the paper figures (isometric plots) and the final Phys. Fluids script
% plotting_ALM_full_lower_pitched.m use the grid as stored, so the paper statement 'Y/D > 0 windward, Y/D < 0
% leeward' (Sec. III B) refers to the stored frame; the negated blocks look like left-overs of an earlier data set.
% Physics remark: a 180 deg rotation about X (Y, Z -> -Y, -Z) requires v, w -> -v, -w and leaves omega_x unchanged;
% mirroring Y alone changes the sign of omega_x. The negated blocks are not consistent with either (grid negated
% but v, w kept for the X-Rotor; omega_x negated for the H-Rotor), and the X-Rotor outline is never flipped.
% Vorticity: vortq = dW/dY - dV/dZ = omega_x [1/s], normalised as omega_x D/U_inf with each rotor's own D;
% the 'conference' block plots -omega_x, the isometric (paper) block +omega_x.
% NOTE: the blocks 'Wake center', 'Streamwise momentum budget', 'Plots for momentum budgets', 'Vertical momentum
% influx' and 'Testing the case of X-rotor with lower pitch' use variables that are not created here (yq, zq, D,
% xq_vertical, yq_vertical, x_vertical, x_lower_pitch); they are left-overs of earlier versions and error as is.
% Run section by section (Ctrl+Enter) for the blocks that are needed.
%% Code to plot the results of ALM for VAWT wakes X vs H - FULL SIZE ROTORS
clear all

%% Colour scheme
% Loading colour scheme
load colour
load tud  % loads struct 'tud' (TU Delft house colours)
% Rest of the colours are loaded through brewermap.m

%% Loading the data set - true set

% Data set of the Phys. Fluids 2024 cases (see header; the TORQUE 2024 figures used an earlier set).
load data_structures_comparison/h
load data_structures_comparison/x
load data_structures_comparison/y_quiver_x
load data_structures_comparison/yq_x
load data_structures_comparison/z_quiver_x
load data_structures_comparison/zq_x
load data_structures_comparison/y_quiver_h
load data_structures_comparison/yq_h
load data_structures_comparison/z_quiver_h
load data_structures_comparison/zq_h

%% Loading the data set - TEST SET
% 
% load data_structures_test/h_new
% load data_structures_test/x
% load data_structures_test/y_quiver_x
% load data_structures_test/yq_x
% load data_structures_test/z_quiver_x
% load data_structures_test/zq_x
% load data_structures_test/y_quiver_h
% load data_structures_test/yq_h
% load data_structures_test/z_quiver_h
% load data_structures_test/zq_h
% load data_structures_test/x_lower_pitch

%% Load constants
% Full-scale geometry and operating point (Phys. Fluids 2024, Table I; TORQUE 2024, Table 1).
D_x = 150;  % X-Rotor tip diameter [m]
H_x = 128.56;  % X-Rotor height (upper + lower blade vertical extent) [m]

D_h = 122.55;  % H-Rotor diameter [m]
H_h = 105.02;  % H-Rotor height (blade span) [m]

U = 12;  % freestream velocity [m/s]
chord_x = 7.5;  % X-Rotor mean chord [m] (not used here)
chord_h = 4.61;  % H-Rotor chord [m]
A = 12870;  % Common for both rotors
AR = 0.857;  % aspect ratio H/D of both rotors [-]

location = 0:10;  % plane labels X/L = 0..10, L = sqrt(A) (index i)
pitch = -10:10:10;  % pitch offsets [deg] (index j)

%% Streamwise velocity contour plots

% Single-plane comparison: plane i = 2 (X/L = 1), pitch j = 1 (-10 deg). Left H-Rotor, right X-Rotor:
% u/U_inf (jet, 9 levels, 0.2-1.1), grey arrows = in-plane velocity (v, w)/U_inf (scale 1.25), black line =
% u/U_inf = 0.95 iso-contour (wake edge), dashed = frontal-area outline (H: |Y| <= D/2, |Z| <= AR*D/2; X: full-scale
% X-Rotor outline normalised by D - root half-width 25/150, upper blade 100/150 at 30 deg cone, lower blade
% 65/150 at 50 deg cone). Lines/arrows are lifted to z = 10 to be visible in view(2).
i = 2;
j = 1;

VelocityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(jet(9))

subplot(1,2,1)

surf(yq_h/D_h, zq_h/D_h, h(i,j).uq/U, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
contour3(yq_h/D_h, zq_h/D_h, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([0.2, 1.1])


subplot(1,2,2)

surf(yq_x/D_x, zq_x/D_x, x(i,j).uq/U, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
quiver3(y_quiver_x/D_x, z_quiver_x/D_x, 10*ones(length(z_quiver_x)), x(i,j).v_quiver/U, x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', colour.grey)
contour3(yq_x/D_x, zq_x/D_x, x(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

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

%% Vorticity plot

% Streamwise vorticity omega_x D/U_inf at plane i = 4 (X/L = 3), pitch j = 1 (-10 deg), plotted on the
% negated (-Y, -Z) grid; the H-Rotor vorticity and vectors are additionally sign-flipped.
i = 4;
j = 1;

VorticityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))

subplot(1,2,1)
surf(-yq_h/D_h, -zq_h/D_h, -h(i,j).vortq/U*D_h, 'edgealpha', 0);  % negated grid; omega_x D/U_inf with an extra minus sign for the H-Rotor
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
quiver3(-y_quiver_h/D_h, -z_quiver_h/D_h, 10*ones(length(z_quiver_h)), -h(i,j).v_quiver/U, -h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 14)
caxis([-2, 2])
view(2)

subplot(1,2,2)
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

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
colorbarpos(1) = 0.93;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Vorticity[-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([-2, 2])

%% Wake center
% NOTE: this block and the next three use yq, zq and D, which are not defined in this script (see header).
% Signed wake-centre deflection of the X-Rotor, the 'centre of mass' form of Phys. Fluids 2024 Eq. (B1) / Fig. 15 (Eq.
% 2 / Fig. 7 use |y|, |z|), evaluated here in the negated frame:
% y_c = int(y dU dA)/int(dU dA), z_c likewise, dU = U_inf - u clipped at >= 0, minus the centroid of the
% X-Rotor frontal polygon (y_centroid, z_centroid in units of D).
%Calculating centroid of X-Rotor as the Z direction of wake center would be
%offset
y1 = [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5];
z1 = [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50)];
polyin = polyshape(y1, z1);
[y_centroid, z_centroid] = centroid(polyin);  % centroid of the X-Rotor frontal polygon (units of D)

for i = 1:4
    for j = 1:3
       
        %X-ROTOR
        U_delta = U - x(i,j).uq;
        U_delta(U_delta < 0) = 0;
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

% Figure 1: y_c/D vs X/D; figure 2: z_c/D vs X/D (red/black/blue = pitch -10/0/+10 deg).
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
% Central-difference gradients du/dy (u_y) and du/dz (u_z) [1/s] of the X-Rotor time-averaged velocity.
for i = 1:4
    for j = 1:3
        x(i,j).u_y = zeros(length(yq));
        x(i,j).u_z = zeros(length(yq));
        for k = 2:length(yq(1,:))-1
            x(i,j).u_y(:,k) = (x(i,j).uq(:,k + 1) - x(i,j).uq(:,k-1))./(yq(:,k+1)-yq(:,k-1));
            
            x(i,j).u_z(k,:) = (x(i,j).uq(k + 1,:) - x(i,j).uq(k-1,:))./(zq(k + 1,:)-zq(k-1,:));
        end
    end
end

%% Plots for momentum budgets

% Advection terms of the streamwise momentum budget for the X-Rotor at i = 2, j = 3 (+10 deg; titles say 0 deg),
% normalised by U_inf^2/D (not divided by u as in Phys. Fluids 2024 Sec. III E). NOTE: the plotted quantities are
% +vq*du/dy and +vq*du/dz, while the colour-bar labels read -v du/dy and -w du/dz (no minus sign, and v instead of w
% in the 'vertical' figure).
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
% Available power of a hypothetical downstream turbine (HDT), Phys. Fluids 2024 Eq. 3:
% C_AP(x_0, y_0) = (1/A) int_S (u/U_inf)^3 dA, S = HDT frontal area (same shape as the rotor) shifted laterally
% by y_0 (step 5 m). Points inside S are selected with inpolygon on the (negated) grid; u is not clipped at
% U_inf (line commented out). Where S extends beyond the sampled plane (|Y| > 1.5D) the missing area
% A - area(S within plane) is added as freestream (u = U_inf). Normalisation uses the common area A = 12870 m^2.
% Computed for planes X/L = 1, 3, 5, 7 and all three pitch cases; stored in x(i,j).ap and h(i,j).ap.
% NOTE: with the data as stored, negating Z applies the X-Rotor window upside down (its large upper trapezoid
% samples the flow below the root) and negating Y mirrors the y_0 axis (windward <-> leeward). The H-Rotor window is
% symmetric, so only its y_0 axis is mirrored. The version used for Phys. Fluids 2024 (calculate_available_power.m)
% does not negate the grid and caps u at U_inf.
% The X-Rotor polygon (lower blade 65 m) has an area of about 12 838 m^2 < A, so the freestream correction
% A - area is always active for the X-Rotor and adds about 0.0025 to C_AP even when S lies fully inside the plane.
% The moving window has specific coordinates of integration for the X-Rotor 
y_window_x = min(-yq_x(1,:)):5:max(-yq_x(1,:));  % lateral offsets y_0 of the HDT centre [m], 5 m steps

%The moving window for the X-turbine 
% X-Rotor frontal polygon [m] (full-scale outline, see the first plot block) and the sampled-plane extent.
xrot_y = D_x*[-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6];
xrot_z = D_x*[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0];
area_X = polyarea(xrot_y, xrot_z);  % X-Rotor frontal area of the polygon [m^2] (not used; A is used below)
domain_y = D_x*[-1.5, -1.5, 1.5, 1.5, -1.5];
domain_z = D_x*[-1.5, 1.5, 1.5, -1.5, -1.5];
domain = polyshape(domain_y, domain_z);  % extent of the sampled plane (|Y|,|Z| <= 1.5 D_x) as a polyshape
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

% The moving window has specific coordinates of integration H-VAWT
% Same for the H-Rotor: rectangle of width D_h and height AR*D_h [m].
y_window_h = min(-yq_h(1,:)):5:max(-yq_h(1,:));

%The moving window for the X-turbine 
hrot_y = D_h*[-0.5, -0.5, 0.5, 0.5, -0.5];
hrot_z = D_h*AR*[-0.5, 0.5, 0.5, -0.5, -0.5];
area_H = polyarea(hrot_y, hrot_z);  % H-Rotor frontal area [m^2] (not used; A is used below)
domain_y = D_h*[-1.5, -1.5, 1.5, 1.5, -1.5];
domain_z = D_h*[-1.5, 1.5, 1.5, -1.5, -1.5];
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

% 4 x 1 tiles (X/L = 1, 3, 5, 7): C_AP vs y_0/D. Solid = H-Rotor HDT, dashed with x = X-Rotor HDT;
% orange/black/cyan = pitch -10/0/+10 deg; grey dashed line = HDT in line with the rotor (y_0 = 0).
AvailablePowerFigure = figure('position',[0,50,800,900], 'renderer', 'OpenGL');
tcl = tiledlayout(4,1, 'TileSpacing', 'tight');
tcl.Padding = 'compact';

% id = find(y_window_x == [0:0.25:1]);

ax1 = nexttile(tcl);
i = find(location == 1);
plot(y_window_h/D_h, h(i,1).ap, '-', 'color', colour.orange, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D_h, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D_h, h(i,3).ap, '-', 'color', colour.cyan, 'DisplayName', 'H - \beta = 10')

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
plot(y_window_h/D_h, h(i,1).ap, '-', 'color', colour.orange, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D_h, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D_h, h(i,3).ap, '-', 'color', colour.cyan, 'DisplayName', 'H - \beta = 10')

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
plot(y_window_h/D_h, h(i,1).ap, '-', 'color', colour.orange, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D_h, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D_h, h(i,3).ap, '-', 'color', colour.cyan, 'DisplayName', 'H - \beta = 10')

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
plot(y_window_h/D_h, h(i,1).ap, '-', 'color', colour.orange, 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window_h/D_h, h(i,2).ap, 'k-', 'DisplayName', 'H - \beta = 0')
plot(y_window_h/D_h, h(i,3).ap, '-', 'color', colour.cyan, 'DisplayName', 'H - \beta = 10')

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

% NOTE: uses xq_vertical, yq_vertical, x_vertical and D, which are not loaded in this script (see header).
% Vertical momentum flux -w u/U_inf^2 on a horizontal (X-Y) plane through the wake for each pitch case
% (3 x 1 tiles), with the rotor's swept circle (radius 0.5 in units of D) drawn at the origin.
MomentumInfluxFigure = figure('position',[0,0,1000,800], 'renderer', 'OpenGL');
tcl = tiledlayout(3,1,'TileSpacing', 'tight');
colormap(brewermap(24,'-RdBu'))

center_x = 0;
center_y = 0;
center_z = 10;  % circle lifted to z = 10 so it shows above the surface
radius = 0.5;  % rotor radius in units of D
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

% Per pitch case j: 4 x 4 panel, rows = planes X/L = 1, 3, 5, 7 (i = 2:2:8), columns = H-Rotor u/U_inf,
% X-Rotor u/U_inf, H-Rotor omega_x D/U_inf, X-Rotor omega_x D/U_inf (vorticity plotted with a minus sign).
% Styling as in the first block; axes limited to |Y|,|Z| <= 1.3D. Same layout as TORQUE 2024 Figs. 3-5 (95 % contour,
% dashed frontal area, in-plane vectors); the published figures show X/D planes of an earlier data set.
for j = 1:3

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
    % saveas(Pitch_contours_velocity_vorticity, sprintf('figures_torque_2024/vel_vort_contour_pitch_%g', pitch(j)), 'png');
%     matlab2tikz(sprintf('figures_torque_2024/vel_vort_contour_pitch_%g.tex', pitch(j)));
end

%% Testing the case of X-rotor with lower pitch as well - velocity

% NOTE: uses x_lower_pitch (load commented out at the top). Compares at plane i = 1 (X/L = 0), pitch j = 3
% (+10 deg): H-Rotor, X-Rotor (x) and X-Rotor with the lower blades pitched as well (x_lower_pitch). This dates from
% when x held the upper-pitch-only cases; in data_structures_comparison x already has both blade sets pitched.
i = 1;
j = 3;

VelocityContour = figure('position',[200,200,1500,450],'renderer','OpenGL');
colormap(jet(9))

subplot(1,3,1)

surf(-yq_h/D_h, -zq_h/D_h, h(i,j).uq/U, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
quiver3(-y_quiver_h/D_h, -z_quiver_h/D_h, 10*ones(length(z_quiver_h)), -h(i,j).v_quiver/U, -h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
contour3(-yq_h/D_h, -zq_h/D_h, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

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

% Same comparison for omega_x D/U_inf at plane i = 2 (X/L = 1), pitch j = 3 (+10 deg).
i = 2;
j = 3;

VorticityContour = figure('position',[200,200,1500,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))

subplot(1,3,1)
surf(-yq_h/D_h, -zq_h/D_h, -h(i,j).vortq/U*D_h, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
quiver3(-y_quiver_h/D_h, -z_quiver_h/D_h, 10*ones(length(z_quiver_h)), -h(i,j).v_quiver/U, -h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)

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

% Isometric view per pitch case (agrees with the caption of Phys. Fluids 2024 Fig. 6): u/U_inf on the planes X/L =
% 1..10 placed at
% x = X/L (the paper shows X/L = 1, 3, 5, 7, 9), with u/U_inf > 1 hidden (NaN) and the top colour bin (1.0 to 1.1) set
% to white; Y, Z normalised by each rotor's D; 3D rotor sketches from
% create_HVAWT_3D / create_XROTOR_3D at the origin. Top tile H-Rotor, bottom tile X-Rotor.
for j = 1:3
tower_height = 150;  % tower height [m] for the 3D sketch
tower_diameter = 5;  % tower diameter [m] for the 3D sketch

IsometricVelocityContour = figure('renderer','OpenGL');
tcl = tiledlayout(2,1,'tilespacing','none');
a = 9;
cmp = jet(a);
colormap(cmp)
h_rotor = create_HVAWT_3D(tower_height, tower_diameter, D_h, 0, "NACA0018.xlsx", chord_h, H_h, pitch(j));  % H-Rotor 3D geometry at azimuth 0 with the case pitch
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D_x, 50, 0, "NACA0018.xlsx", [10,5], [14,7], [0.25,0.5], 100, 62.5, 0, 30, 50);  % X-Rotor 3D geometry: strut 50 m, chords [root tip] upper [10 5], lower [14 7] m, pitch-axis chord fractions [0.25 0.5], spans 100/62.5 m, cone 30/50 deg

%H-Rotor
nexttile(tcl)
surf(h_rotor.tower.x/D_h,h_rotor.tower.y/D_h,h_rotor.tower.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(h_rotor.strut1.x/D_h,h_rotor.strut1.y/D_h,h_rotor.strut1.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
surf(h_rotor.strut2.x/D_h,h_rotor.strut2.y/D_h,h_rotor.strut2.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
surf(h_rotor.strut3.x/D_h,h_rotor.strut3.y/D_h,h_rotor.strut3.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
surf(h_rotor.strut4.x/D_h,h_rotor.strut4.y/D_h,h_rotor.strut4.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')

surf(h_rotor.blade1.x/D_h,h_rotor.blade1.y/D_h,h_rotor.blade1.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
surf(h_rotor.blade2.x/D_h,h_rotor.blade2.y/D_h,h_rotor.blade2.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')

for i = find(location == 1):find(location == 10)
    norm_vel = h(i,j).uq/U;
    norm_vel(norm_vel>1) = nan;  % hide u >= U_inf (freestream) as in the paper figure
    surf(ones(length(yq_h)).*location(i), yq_h/D_h, zq_h/D_h, norm_vel, 'edgealpha', 0);
    ylim([-1.25,1.25])
    zlim([-1,1])
    plot3([location(i), location(i), location(i), location(i), location(i)],[-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], '--k', 'LineWidth',1.25)
    % quiver3(ones(length(y_quiver_h)).*location(i),y_quiver_h/D_h, z_quiver_h/D_h, zeros(length(h(i,j).v_quiver/U)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    contour3(0.1+ones(length(yq_h)).*location(i), yq_h/D_h, zq_h/D_h, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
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
v = [3.5 -5 2];  % camera direction for the isometric view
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
index = round(1 + (a-1)/diff(cx)*(1.1 - cx(1)));  % = 9 for a = 9 and caxis [0.2 1.1]: the top colour bin (u/U_inf 1.0-1.1) is set to white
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

% Isometric view of omega_x D/U_inf per pitch case (likely Phys. Fluids 2024 Fig. 5); |omega_x D/U_inf| < 0.025
% is hidden (NaN) to show only the vortex cores; black line = u/U_inf = 0.95 contour.
for j = 1:3
tower_height = 150;
tower_diameter = 5;

IsometricVorticityContour = figure('renderer','OpenGL');
tcl = tiledlayout(2,1,'tilespacing','none');
colormap(brewermap(11,'-RdBu'))
h_rotor = create_HVAWT_3D(tower_height, tower_diameter, D_h, 0, "NACA0018.xlsx", chord_h, H_h, pitch(j));
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D_x, 50, 0, "NACA0018.xlsx", [10,5], [14,7], [0.25,0.5], 100, 62.5, 0, 30, 50);

%H-Rotor
nexttile(tcl)
surf(h_rotor.tower.x/D_h,h_rotor.tower.y/D_h,h_rotor.tower.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
hold on               
daspect([1 1 1])
surf(h_rotor.strut1.x/D_h,h_rotor.strut1.y/D_h,h_rotor.strut1.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
surf(h_rotor.strut2.x/D_h,h_rotor.strut2.y/D_h,h_rotor.strut2.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
surf(h_rotor.strut3.x/D_h,h_rotor.strut3.y/D_h,h_rotor.strut3.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
surf(h_rotor.strut4.x/D_h,h_rotor.strut4.y/D_h,h_rotor.strut4.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')

surf(h_rotor.blade1.x/D_h,h_rotor.blade1.y/D_h,h_rotor.blade1.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')
surf(h_rotor.blade2.x/D_h,h_rotor.blade2.y/D_h,h_rotor.blade2.z/D_h - tower_height/D_h + H_h/4/D_h,'FaceColor','k')

for i = find(location == 1):find(location == 10)
    norm_vort = h(i,j).vortq/U*D_h;
    norm_vort(norm_vort > -0.025 & norm_vort < 0.025) = nan;  % hide weak vorticity |omega_x D/U_inf| < 0.025
    surf(ones(length(yq_h)).*location(i), yq_h/D_h, zq_h/D_h, norm_vort, 'edgealpha', 0);
    ylim([-1.25,1.25])
    zlim([-1,1])
    plot3([location(i), location(i), location(i), location(i), location(i)],[-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], '--k', 'LineWidth',1.25)
    % quiver3(ones(length(y_quiver_h)).*location(i),y_quiver_h/D_h, z_quiver_h/D_h, zeros(length(h(i,j).v_quiver/U)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 1.25, 'color', colour.grey)
    contour3(0.1+ones(length(yq_h)).*location(i), yq_h/D_h, zq_h/D_h, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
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