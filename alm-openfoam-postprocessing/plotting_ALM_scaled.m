% plotting_ALM_scaled.m - early ALM (turbinesFoam) wake comparison of a small-scale H-Rotor and X-Rotor
% (D = 0.3 m, U_inf = 5 m/s, case tag 'Re2e4') with blade pitch offsets -10/0/+10 deg, on Y-Z planes at
% X/D = 1, 3, 5, 7. Not linked to a publication (exploratory). Possibly a precursor of the full-scale study (TORQUE
% 2024; Phys. Fluids 36, 127161,
% 2024), which uses the same metrics - not confirmed; the figures of this script are not in those papers.
% Sections: u/U_inf contours (H vs X), streamwise vorticity omega_x D/U_inf, wake-centre deflection y_c, z_c vs X/D,
% lateral/vertical advection terms of the streamwise momentum budget, and the available power C_AP of a
% hypothetical downstream turbine vs its lateral offset y_0/D.
% Inputs : data_structures/h.mat, x.mat (struct arrays h(i,j), x(i,j): i = plane 1..4 -> X/D = 1, 3, 5, 7;
%          j = pitch -10, 0, +10 deg; fields uq, vq, wq [m/s] and vortq [1/s] on the yq/zq grid, v_quiver/w_quiver
%          on the coarse grid, X [m]), yq, zq, y_quiver, z_quiver [m] - all written by create_data_structures_ALM.m
%          (cases X_rotor_small/Xrotor_P<pitch> and Ming_rotor/P<pitch>, files *_Re2e4_xd_<X/D>.csv); colour.mat;
%          brewermap.m. Coordinates: rotor centred at Y = Z = 0 (X-Rotor: Z = 0 at the blade root).
% Output : figures only (saveas commented out).
% NOTE: in the vorticity and momentum-budget blocks the panel titles say beta = 0 deg but j = 3 (+10 deg) is plotted.
% NOTE: the X-Rotor in-plane vectors and advection terms are plotted with the opposite sign (-v, -w) to the
% H-Rotor; the reason (e.g. a mirrored rotation direction in that case set-up) is not stated in the code.
% 'Re2e4' is only the tag in the case file names; its reference length and velocity are not stated.
% Physics remark: a frame change Y -> -Y (with v -> -v) leaves v du/dy unchanged, and a 180 deg rotation about X
% (Y, Z -> -Y, -Z; v, w -> -v, -w) leaves both advection terms and omega_x unchanged, while the vectors would then
% also have to be drawn at the mirrored positions. Negating only v, w on the unchanged grid is therefore not a
% consistent change of frame; treat the X-Rotor signs in these exploratory blocks with care.
% Windward/leeward (Y > 0 windward in the papers) has not been verified for these small-scale cases.
%% Code to plot the results of ALM for VAWT wakes
clear all

%% Colour scheme
% Loading colour scheme
load colour
% Rest of the colours are loaded through brewermap.m

%% Loading the data set

load data_structures/h
load data_structures/x
load data_structures/y_quiver
load data_structures/yq
load data_structures/z_quiver
load data_structures/zq

%% Load constants
% Model-scale constants shared by both rotors.
D = 0.3;  % rotor diameter [m]
H = D;  % rotor height [m] (AR = 1)
U = 5;  % freestream velocity [m/s]
chord = 0.03;  % chord [m] (not used here)
area_H = D*H;  % H-Rotor frontal area [m^2]
% area_X = 0.0254; %% This is wrong!!!!

Height_upper = 0.1732;  % vertical extent of the X-Rotor upper blades [m] (not used here)
Height_lower = 0.0836;  % vertical extent of the X-Rotor lower blades [m] (not used here)

location = 1:2:7;  % X/D of the four sampled planes (index i)
pitch = -10:10:10;  % pitch offsets [deg] (index j)

%% Streamwise velocity contour plots

% Velocity contours at plane i = 2 (X/D = 3), pitch j = 1 (-10 deg; the titles say 0 deg).
% Left: H-Rotor, right: X-Rotor. u/U_inf (jet, 11 levels) with in-plane (v,w)/U_inf vectors; black outlines =
% frontal areas (square of side D for the H-Rotor; X-Rotor outline with full-scale proportions normalised by D:
% root half-width 1/6, upper blade 100/150 at 30 deg cone, lower blade 65/150 at 50 deg cone).
i = 2;
j = 1;

VelocityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(jet(11))

subplot(1,2,1)

surf(yq/D, zq/D, h(i,j).uq/U, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], 'k')
quiver3(y_quiver/D, z_quiver/D, 10*ones(length(z_quiver)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([0.2, 1.1])


subplot(1,2,2)

surf(yq/D, zq/D, x(i,j).uq/U, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on

plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], 'k')   
quiver3(y_quiver/D, z_quiver/D, 10*ones(length(z_quiver)), -x(i,j).v_quiver/U, -x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', colour.grey)
xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([0.2, 1.1])

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(3)=colorbarpos(3)*3.75;
colorbarpos(1) = 0.93;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Streamwise induced [-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([0.2, 1.1])
% saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');

%% Vorticity plot
% Streamwise vorticity omega_x D/U_inf at plane i = 3 (X/D = 5), pitch j = 3 (+10 deg).
i = 3;
j = 3;

VorticityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))

subplot(1,2,1)
surf(yq/D, zq/D, h(i,j).vortq/U*D, 'edgealpha', 0);  % omega_x D/U_inf
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on
plot3([-0.5, -0.5, 0.5, 0.5, -0.5],[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], 'k')
quiver3(y_quiver/D, z_quiver/D, 10*ones(length(z_quiver)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
caxis([-1, 1])
view(2)

subplot(1,2,2)
surf(yq/D, zq/D, x(i,j).vortq/U*D, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on
plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], 'k')   
quiver3(y_quiver/D, z_quiver/D, 10*ones(length(z_quiver)), -x(i,j).v_quiver/U, -x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', colour.grey)
xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([-1, 1])

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Vorticity[-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
caxis([-1, 1])

%% Wake center
% Signed wake-centre deflection, the 'centre of mass' form of Phys. Fluids 2024 Eq. (B1) / Fig. 15 (Eq. 2 / Fig. 7 use
% |y|, |z|):
% y_c = int(y dU dA) / int(dU dA), z_c likewise, with velocity deficit dU = U_inf - u clipped at >= 0.
% For the X-Rotor the centroid of its frontal polygon (y_centroid, z_centroid, in units of D) is subtracted,
% since its frontal area is not centred at Z = 0.
%Calculating centroid of X-Rotor as the Z direction of wake center would be
%offset
y1 = [-1/6, -0.5, 0.5, 1/6, 0.5, -0.5];
z1 = [0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50)];
polyin = polyshape(y1, z1);  % X-Rotor frontal outline as a polygon (units of D)
[y_centroid, z_centroid] = centroid(polyin);  % centroid of the X-Rotor frontal area (units of D)

for i = 1:4
    for j = 1:3
        %H-ROTOR
        U_delta = U - h(i,j).uq;
        U_delta(U_delta < 0) = 0;
        %Lateral deflection
        num = trapz(yq(1,:), trapz(zq(:,1), yq.*U_delta));
        den = trapz(yq(1,:), trapz(zq(:,1), U_delta));
        h(i,j).wake_center_y = num/den;
        
        %Vertical deflection
        num = trapz(yq(1,:), trapz(zq(:,1), zq.*U_delta));
        den = trapz(yq(1,:), trapz(zq(:,1), U_delta));
        h(i,j).wake_center_z = num/den;
        
        %X-ROTOR
        U_delta = U - x(i,j).uq;
        U_delta(U_delta < 0) = 0;
        %Lateral deflection
        num = trapz(yq(1,:), trapz(zq(:,1), yq.*U_delta));
        den = trapz(yq(1,:), trapz(zq(:,1), U_delta));
        x(i,j).wake_center_y = num/den - y_centroid*D;
        
        %Vertical deflection
        num = trapz(yq(1,:), trapz(zq(:,1), zq.*U_delta));
        den = trapz(yq(1,:), trapz(zq(:,1), U_delta));
        x(i,j).wake_center_z = num/den - z_centroid*D;
    end
end

%% Plots for the wake center shift

% Figure 1: lateral wake deflection y_c/D vs X/D; figure 2: vertical deflection z_c/D vs X/D.
% Red/black/blue = pitch -10/0/+10 deg; markers 'x' = X-Rotor. X(1) is the streamwise plane position [m].
figure(1)
for i = 1:4
    plot(h(i,1).X(1)/D, h(i,1).wake_center_y/D, '--', 'color', 'r', 'DisplayName', 'H - \beta = -10')
    hold on
    plot(h(i,2).X(1)/D, h(i,2).wake_center_y/D, '-', 'color', 'k', 'DisplayName', 'H - \beta = 0')
    plot(h(i,3).X(1)/D, h(i,3).wake_center_y/D, '-.', 'color', 'b', 'DisplayName', 'H - \beta = 10')
    plot(x(i,1).X(1)/D, x(i,1).wake_center_y/D, '--x', 'color', 'r', 'DisplayName', 'X - \beta = -10')
    plot(x(i,2).X(1)/D, x(i,2).wake_center_y/D, '-x', 'color', 'k', 'DisplayName', 'X - \beta = 0')
    plot(x(i,3).X(1)/D, x(i,3).wake_center_y/D, '-.x', 'color', 'b', 'DisplayName', 'X - \beta = 10')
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
    plot(h(i,1).X(1)/D, h(i,1).wake_center_z/D, '--', 'color', 'r', 'DisplayName', 'H - \beta = -10')
    hold on
    plot(h(i,2).X(1)/D, h(i,2).wake_center_z/D, '-', 'color', 'k', 'DisplayName', 'H - \beta = 0')
    plot(h(i,3).X(1)/D, h(i,3).wake_center_z/D, '-.', 'color', 'b', 'DisplayName', 'H - \beta = 10')
    plot(x(i,1).X(1)/D, x(i,1).wake_center_z/D, '--x', 'color', 'r', 'DisplayName', 'X - \beta = -10')
    plot(x(i,2).X(1)/D, x(i,2).wake_center_z/D, '-x', 'color', 'k', 'DisplayName', 'X - \beta = 0')
    plot(x(i,3).X(1)/D, x(i,3).wake_center_z/D, '-.x', 'color', 'b', 'DisplayName', 'X - \beta = 10')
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
% Central-difference gradients du/dy (u_y) and du/dz (u_z) of the time-averaged streamwise velocity on the
% yq/zq grid [1/s]; boundary rows/columns stay zero.
for i = 1:4
    for j = 1:3
        h(i,j).u_y = zeros(length(yq));
        h(i,j).u_z = zeros(length(yq));
        x(i,j).u_y = zeros(length(yq));
        x(i,j).u_z = zeros(length(yq));
        for k = 2:length(yq(1,:))-1
            h(i,j).u_y(:,k) = (h(i,j).uq(:,k + 1) - h(i,j).uq(:,k-1))./(yq(:,k+1)-yq(:,k-1));
            
            h(i,j).u_z(k,:) = (h(i,j).uq(k + 1,:) - h(i,j).uq(k-1,:))./(zq(k + 1,:)-zq(k-1,:));
            
            x(i,j).u_y(:,k) = (x(i,j).uq(:,k + 1) - x(i,j).uq(:,k-1))./(yq(:,k+1)-yq(:,k-1));
            
            x(i,j).u_z(k,:) = (x(i,j).uq(k + 1,:) - x(i,j).uq(k-1,:))./(zq(k + 1,:)-zq(k-1,:));
        end
    end
end

%% Plots for momentum budgets

% Advection terms of the streamwise momentum budget at plane i = 2 (X/D = 3), pitch j = 3 (+10 deg):
% lateral term -v du/dy and vertical term -w du/dz, normalised by U_inf^2/D (not divided by u as in Phys. Fluids 2024
% Sec. III E). The X-Rotor tiles plot +vq*du/dy and +vq*du/dz (no minus sign). Green dashed = u = U_inf contour.
% NOTE: the vertical-term figure multiplies by vq (v), not wq (w), although the colour-bar label is -w du/dz.
LateralMomentumContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))

i = 2;
j = 3;

subplot(1,2,1)
surf(yq/D, zq/D, (-h(i,j).vq.*h(i,j).u_y)*D/U^2, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on
plot3([-0.5, -0.5, 0.5, 0.5, -0.5],[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], 'k')
contour3(yq/D, zq/D, h(i,j).uq/U, [1 1], '--', 'color', colour.pastel_green, 'LineWidth',1)
xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([-0.3, 0.3])

subplot(1,2,2)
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


VerticalMomentumContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))

subplot(1,2,1)
surf(yq/D, zq/D, (-h(i,j).vq.*h(i,j).u_z)*D/U^2, 'edgealpha', 0);
xlim([-1.5, 1.5])
ylim([-1.5, 1.5])
hold on
plot3([-0.5, -0.5, 0.5, 0.5, -0.5],[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], 'k')
contour3(yq/D, zq/D, h(i,j).uq/U, [1 1], '--', 'color', colour.pastel_green, 'LineWidth',1)
% quiver3(y_quiver/D, z_quiver/D, 10*ones(length(z_quiver)), -x(i,j).v_quiver/U, -x(i,j).w_quiver/U, 10*zeros(length(x(i,j).v_quiver)), 1.25, 'color', grey)
xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-1.5:0.5:1.5])
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
caxis([-0.3, 0.3])

subplot(1,2,2)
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
% The moving window has specific coordinates of integration. 
% Available power of a hypothetical downstream turbine (HDT) with lateral offset y_0 (cf. Phys. Fluids 2024
% Eq. 3): C_AP(y_0) = (1/A) int_S (u/U_inf)^3 dA over the HDT frontal area S centred at y_0, u clipped at U_inf; here
% A = area of S itself (area_H = D*H, area_X = polygon area), not a common A.
% Parts of S outside the sampled plane (|Y| > 1.5D) are assumed to see U_inf.
% H-Rotor HDT: rectangle |y - y_0| <= D/2, |z| <= H/2.
y_window = min(yq(1,:)):0.01:max(yq(1,:));   % Array containing the y0 values of the moving window of integration. This ranges from -1.5D to 1.5D.
for i = 1:4   % to loop through all the downstream planes (in this case, X/D = 1, 3, 5, 7.
    for j = 1:3 % To loop through all the pitch cases (-10, 0, 10)
        for k = 1:length(y_window)  %To loop through the moving window locations
            
            %Mesh grid - common for both rotors
            % yq = -1.5*D:0.001:1.5*D;
            % zq = -1.5*D:0.001:1.5*D;
            % [yq, zq] = meshgrid(yq, zq);

            mask_y = abs(yq(1,:) - y_window(k)) <= 0.5*D;  %yq is the y_query points belonging to the extracted domain plane of the simulation. Same as zq.
            % In the previous step, I wanted to limit the region of yq to
            % the region of integration (which is abs(yq - y_window) <= Radius
            % of turbine. This is one of the integral limits. So I am
            % creating this mask.
            mask_z = abs(zq(:,1))<= 0.5*H; %This is the other integral limit to complete the surface integral. Second mask.
            U_masked = h(i,j).uq(mask_z, mask_y); %Now, I am masking the uq (or streamwise velocity query points) to limit to the integration region
            %The data structure 'h' is the simulation for Huang's turbine.
            %uq is the streamwise velocity points of the domain plane
            U_masked(U_masked > U) = U; %In my simulation, sometimes velocity values were above freestream velocity - U. I am being conservative and limiting those values to the freestream values
            U_masked = U_masked./U; %Non-dimensionalising velocity with freestream velocity 'U'.
            y = yq(1,mask_y); %Limiting yq to integral limits by applying the masks.
            z = zq(mask_z,1); %Limiting zq to integral limits by applying the masks.
            ap = trapz(y, trapz(z, U_masked.^3)); %ap is available power. Integrating over the window of the turbine.
            check_area = abs(y(1) - y(end))*abs(z(1) - z(end));  %So, if the abs(y0) exceeds 1D, then part of the integration window lies outside the extracted domain data. I am doing a check to see how much area is outside.
            if check_area < area_H
                ap = ap + area_H - check_area; %This is assuming the velocities beyond 1.5D are all freestream. This can be wrong, but it is the only thing I can think of at the moment. Welcome to improvements.
            end
            h(i,j).ap(k) = ap/area_H; %Non-dimensionalising the value with the frontal area of Huang's turbine.
        end
    end
end

%The moving window for the X-turbine 
% X-Rotor HDT: the X-shaped frontal polygon (xrot_y, xrot_z) [m] shifted laterally by y_0; points inside are
% selected with inpolygon and the missing area outside the sampled domain is again added as freestream.
xrot_y = D*[-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6];
xrot_z = D*[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0];
area_X = polyarea(xrot_y, xrot_z);  % X-Rotor frontal area of the polygon [m^2]
domain_y = D*[-1.5, -1.5, 1.5, 1.5, -1.5];
domain_z = D*[-1.5, 1.5, 1.5, -1.5, -1.5];
domain = polyshape(domain_y, domain_z);  % extent of the sampled plane (|Y|, |Z| <= 1.5D) as a polyshape
for i = 1:4
    for j = 1:3
        for k = 1:length(y_window)
            mask = inpolygon(yq(:,:) - y_window(k), zq(:,:), xrot_y, xrot_z);  %This gives a mask that returns 1 if the point lies inside moving window
            U_masked = x(i,j).uq.*mask;  % To get the velocities that are only in the mask
            U_masked(U_masked > U) = U;
            U_masked = U_masked./U;
            y = yq(1,:);
            z = zq(:,1);
            
            ap = trapz(y, trapz(z, U_masked.^3));  %All the 0 velocites would not contribute to the integration at all
            check_y = (xrot_y + y_window(k));
            check_z = xrot_z;
            check_polyshape = polyshape(check_y, xrot_z);
            check_intersection = intersect(domain, check_polyshape);
            check_area = area(check_intersection);
            if check_area < area_X
                ap = ap + area_X - check_area;
            end
            x(i,j).ap(k) = ap/area_X;
        end
    end
end

%% Plot Available Power

% C_AP vs y_0/D for the four planes (one tile per X/D). Red/black/blue = pitch -10/0/+10 deg; 'x' markers =
% X-Rotor (every marker_occur-th point); grey dashed line = HDT in line with the rotor (y_0 = 0).
AvailablePowerFigure = figure('position',[0,0,800,900], 'renderer', 'OpenGL');
tcl = tiledlayout(4,1);

marker_occur = 5;  % draw a marker every 5th y_0 point

nexttile(tcl)
i = 1;
plot(y_window/D, h(i,1).ap, '--', 'color', 'r', 'DisplayName', 'H - \beta = -10')
hold on
plot(y_window/D, h(i,2).ap, 'k', 'DisplayName', 'H - \beta = 0')
plot(y_window/D, h(i,3).ap, '-.', 'color', 'b', 'DisplayName', 'H - \beta = 10')

plot(y_window/D, x(i,1).ap, '--x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'r', 'DisplayName', 'X - \beta = -10')
plot(y_window/D, x(i,2).ap, '-x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'k', 'DisplayName', 'X - \beta = 0')
plot(y_window/D, x(i,3).ap, '-.x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'b', 'DisplayName', 'X - \beta = 10')

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
xlabel('y_0/D')
ylabel(sprintf('X/D = %g', location(i)))
xlim([-1.5, 1.5])
ylim([0.1, 1.2])

legend('location', 'northoutside' ,'orientation', 'horizontal')

nexttile(tcl)
i = 2;
plot(y_window/D, h(i,1).ap, '--', 'color', 'r')
hold on
plot(y_window/D, h(i,2).ap, 'k')
plot(y_window/D, h(i,3).ap, '-.', 'color', 'b')
plot(y_window/D, x(i,1).ap, '--x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'r')
plot(y_window/D, x(i,2).ap, '-x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'k')
plot(y_window/D, x(i,3).ap, '-.x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'b')
xline(0, '--', 'color', colour.grey, 'linewidth', 2) 
xlabel('y_0/D')
ylabel(sprintf('X/D = %g', location(i)))
xlim([-1.5, 1.5])
ylim([0.1, 1.2])

nexttile(tcl)
i = 3;
plot(y_window/D, h(i,1).ap, '--', 'color', 'r')
hold on
plot(y_window/D, h(i,2).ap, 'k')
plot(y_window/D, h(i,3).ap, '-.', 'color', 'b')
plot(y_window/D, x(i,1).ap, '--x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'r')
plot(y_window/D, x(i,2).ap, '-x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'k')
plot(y_window/D, x(i,3).ap, '-.x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'b')
xline(0, '--', 'color', colour.grey, 'linewidth', 2) 
xline(0, '--', 'color', colour.grey, 'linewidth', 2) 
xlabel('y_0/D')
ylabel(sprintf('X/D = %g', location(i)))
xlim([-1.5, 1.5])
ylim([0.1, 1.2])

nexttile(tcl)
i = 4;
plot(y_window/D, h(i,1).ap, '--', 'color', 'r')
hold on
plot(y_window/D, h(i,2).ap, 'k')
plot(y_window/D, h(i,3).ap, '-.', 'color', 'b')
plot(y_window/D, x(i,1).ap, '--x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'r')
plot(y_window/D, x(i,2).ap, '-x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'k')
plot(y_window/D, x(i,3).ap, '-.x', 'MarkerIndices',1:marker_occur:length(x(i,1).ap), 'color', 'b')
xline(0, '--', 'color', colour.grey, 'linewidth', 2) 
xlabel('y_0/D')
ylabel(sprintf('X/D = %g', location(i)))
xlim([-1.5, 1.5])
ylim([0.1, 1.2])