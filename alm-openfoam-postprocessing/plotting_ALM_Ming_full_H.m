% plotting_ALM_Ming_full_H.m - wake contours from the ALM (turbinesFoam) simulation of Ming Huang's 160 m H-Rotor
% (D = H = 160 m, c = 4 m, U_inf = 10 m/s as set below; case Ming_rotor/L005_NDS with a polar file NACA0025_5e6; 'NDS'
% presumably = no dynamic stall, 'L005' not explained),
% compared with the author's own full-scale H-Rotor (D = 122.55 m, Phys. Fluids 2024). Exploratory/check script
% (presumably a test of the 160 m H-Rotor set-up later used in the wind-farm study, JRSE 2026, where the rotor has
% NACA0021 blades and polars at Re 1.5e7); Not linked to a publication.
% Sections: (1) u/U_inf on Y-Z planes X/L = 1, 3, 5, 7 for Ming's rotor (4 x 1 tiles); (2) streamwise vorticity
% omega_x D/U_inf (4 x 3 tiles) - this block was copied from the X-Rotor script and references variables that do
% not exist here (x_lower, yq, zq, D_x, y_quiver, z_quiver, path_name), so it errors as is; (3) u/U_inf for the
% author's H-Rotor at pitch -10/0/+10 deg (4 x 3 tiles).
% Inputs : data_structures_test/h_ming.mat (+ yq_h_ming, zq_h_ming, y_quiver_h_ming, z_quiver_h_ming [m]) written by
%          create_data_structures_Ming_H.m (planes hvawt_Re5e6_xL_<n>.csv, n = X/L = 0..10, L = sqrt(A));
%          data_structures_test/h_new.mat (expected to contain the struct 'h' used in section 3; producer not
%          identified) + yq_h, zq_h, y_quiver_h, z_quiver_h; colour.mat, tud.mat (TU Delft colours), brewermap.m.
%          Struct arrays are indexed (i, j) = (plane index into location = 0:10, pitch index).
% Output : figures; all saveas calls except the one in section 2 are commented out.
%% Code to plot the results of ALM for VAWT wakes for Ming's 160m H-Rotor
clear all

%% Colour scheme
% Loading colour scheme
load colour
load tud  % loads struct 'tud' (TU Delft house colours)
% Rest of the colours are loaded through brewermap.m

%% Loading the data set

%To load the case of Ming's H-Rotor
load data_structures_test/h_ming
load data_structures_test/y_quiver_h_ming
load data_structures_test/yq_h_ming
load data_structures_test/z_quiver_h_ming
load data_structures_test/zq_h_ming

% To load the case of my H-Rotor
load data_structures_test/h_new
load data_structures_test/y_quiver_h
load data_structures_test/yq_h
load data_structures_test/z_quiver_h
load data_structures_test/zq_h


%% Load constants

% Ming Huang's H-Rotor constants.
D_h_ming = 160;  % rotor diameter [m]
H_h_ming = 160;  % rotor height [m]
U_ming = 10;  % freestream velocity [m/s]
chord_h_ming = 4;  % chord [m]
% Frontal area H*D [m^2] (the trailing comment is inherited from the X vs H script).
A_ming = D_h_ming^2;  % Common for both rotors
AR = 1;  % aspect ratio H/D [-]
L_ming = sqrt(A_ming);  % momentum length scale L = sqrt(A) [m]

location = 0:10;  % plane labels X/L = 0..10 (index i)
pitch = 0;  % pitch offset [deg] of the single Ming case

% Path to store images for the journal
% path_name = '../../Publications/Journals/Wake recovery of X-Rotor with lower blade pitch/figures/';

%% Streamwise velocity
% Ming's rotor, u/U_inf on the Y/D-Z/D plane viewed from the top (jet, 10 levels, 0.2-1.2), dashed square =
% rotor frontal area (AR = 1), grey arrows = in-plane velocity (v, w)/U_inf (scale 1.25), black line =
% u/U_inf = 0.95 iso-contour (wake edge). Lines/arrows are lifted to z = 10 to be visible in view(2).
VelocityContour = figure('position',[50,50,300,900],'renderer', 'OpenGL');
tcl = tiledlayout(4,1, 'TileSpacing', 'compact');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
colormap(jet(10))

for i = 2:2:8  %should give x/L = 1,3,5,7

    for j = 1  %Should give pitch -10, 0, 10
        nexttile(tcl)

        surf(yq_h_ming/D_h_ming, zq_h_ming/D_h_ming, h_ming(i,j).uq/U_ming, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h_ming/D_h_ming, z_quiver_h_ming/D_h_ming, 10*ones(length(z_quiver_h_ming)), h_ming(i,j).v_quiver/U_ming, h_ming(i,j).w_quiver/U_ming, 10*zeros(length(h_ming(i,j).v_quiver/U_ming)), 1.25, 'color', colour.grey)
        contour3(yq_h_ming/D_h_ming, zq_h_ming/D_h_ming, h_ming(i,j).uq/U_ming, [0.95 0.95], 'color', 'k', 'LineWidth',1)


        xticks([])
        yticks([])

        if pitch(j) == -10
            yticks([-1.5:0.5:1.5])
        end

        if location(i) == 7
            xticks([-1.5:0.5:1.5])
        end

        if location(i) == 1
            title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        end
        view(2)
        caxis([0.2, 1.2])
    end

    if location(i) == 1
        cbar = colorbar('northoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.39;
        colorbarpos(2) = 0.955;
        cbar.Label.VerticalAlignment = 'baseline';
        cbar.Label.Position = [0.0 0.2];
        ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
        set(cbar,'Position',colorbarpos);
        caxis([0.2, 1.2])
    end

    txt = {sprintf('X/L = %g', location(i))};
    text(1.6, 0, 50, txt, 'FontSize', 12, 'interpreter', 'latex')  % label of the row (X/L) placed to the right of the tile

end
xlabel(tcl, 'Y/D', 'FontSize', 12, 'interpreter', 'latex');
ylabel(tcl, 'Z/D', 'FontSize', 12, 'interpreter', 'latex');

% saveas(VelocityContour, sprintf(append(path_name,'vel_contour_characteristic_L')), 'png');
%% Streamwise vorticity
% omega_x D/U_inf contours with the X-Rotor outline (copied from the X-Rotor lower-pitch script).
% NOTE: x_lower, yq, zq, D_x, y_quiver, z_quiver and path_name are not defined in this script.
VorticityContour = figure('position',[50,50,900,900],'renderer', 'OpenGL');
tcl = tiledlayout(4,3, 'TileSpacing', 'tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
colormap(brewermap(11,'-RdBu'))

for i = 2:2:8  %should give x/D = 1,3,5,7

    for j = 1:3  %Should give pitch -10, 0, 10
        nexttile(tcl)

        surf(yq/D_x, zq/D_x, x_lower(i,j).vortq/U*D_x, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-1/6, -0.5, 0.5, 1/6, 0.5, -0.5, -1/6],[0, 1/1.5*cosd(30), 1/1.5*cosd(30), 0, -0.65/1.5*cosd(50), -0.65/1.5*cosd(50), 0], 10*[1,1,1,1,1,1,1], '--k', 'LineWidth',2)   
        quiver3(y_quiver/D_x, z_quiver/D_x, 10*ones(length(z_quiver)), x_lower(i,j).v_quiver/U, x_lower(i,j).w_quiver/U, 10*zeros(length(x_lower(i,j).v_quiver)), 1, 'color', tud.grey)
        contour3(yq/D_x, zq/D_x, x_lower(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)

        xticks([])
        yticks([ ])

        if pitch(j) == -10
            yticks([-1.5:0.5:1.5])
        end

        if location(i) == 7
            xticks([-1.5:0.5:1.5])
        end
        if location(i) == 1
            title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        end
        view(2)
        caxis([-2, 2])
    end

    if location(i) == 1
        cbar = colorbar('northoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.39;
        colorbarpos(2) = 0.96;
        cbar.Label.VerticalAlignment = 'baseline';
        cbar.Label.Position = [-3.0 0.25];
        ylabel(cbar,'$\overline{\omega}_x D/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
        set(cbar,'Position',colorbarpos);
        caxis([-2, 2])
    end

    txt = {sprintf('X/L = %g', location(i))};
    text(1.6, 0, 50, txt, 'FontSize', 12, 'interpreter', 'latex')

end
xlabel(tcl, 'Y/D', 'FontSize', 12, 'interpreter', 'latex');
ylabel(tcl, 'Z/D', 'FontSize', 12, 'interpreter', 'latex');

% saveas(VorticityContour, sprintf(append(path_name,'vort_contour')), 'png');
saveas(VorticityContour, sprintf(append(path_name,'vort_contour_characteristic_L')), 'png');


%% Load constants - my H-Rotor

% Constants of the author's full-scale H-Rotor (Phys. Fluids 2024, Table I).
D_h = 122.55;  % H-Rotor diameter [m]
H_h = 105.02;  % H-Rotor height [m]
U = 12;  % freestream velocity [m/s]
chord_h = 13.68;  % [m] NOTE: differs from the 4.61 m of Phys. Fluids 2024; 13.68 m gives N*c/D = 2*13.68/122.55 = 0.223, the solidity of the TORQUE 2024 H-Rotor (Table 1), i.e. the earlier scaling; not used below
A = 12870;  % Common for both rotors
AR = 0.857;  % aspect ratio H/D [-]

location = 0:10;
pitch = -10:10:10;  % pitch offsets [deg] (index j)
%% Streamwise velocity - my H-Rotor

% Author's H-Rotor, u/U_inf for pitch -10, 0, +10 deg (columns) at X/L = 1, 3, 5, 7 (rows); same styling as above.
VelocityContour = figure('position',[50,50,900,900],'renderer', 'OpenGL');
tcl = tiledlayout(4,3, 'TileSpacing', 'tight');  %Forms a 4 X 3 panel for 4 streamwise locations and 3 pitch offset conditions
colormap(jet(10))

for i = 2:2:8  %should give x/L = 1,3,5,7

    for j = 1:3  %Should give pitch -10, 0, 10
        nexttile(tcl)

        surf(yq_h/D_h, zq_h/D_h, h(i,j).uq/U, 'edgealpha', 0);
        xlim([-1.5, 1.5])
        ylim([-1.5, 1.5])
        hold on
        plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], '--k', 'LineWidth',2)
        quiver3(y_quiver_h/D_h, z_quiver_h/D_h, 10*ones(length(z_quiver_h)), h(i,j).v_quiver/U, h(i,j).w_quiver/U, 10*zeros(length(h(i,j).v_quiver/U)), 1.25, 'color', colour.grey)
        contour3(yq_h/D_h, zq_h/D_h, h(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)


        xticks([])
        yticks([ ])

        if pitch(j) == -10
            yticks([-1.5:0.5:1.5])
        end

        if location(i) == 7
            xticks([-1.5:0.5:1.5])
        end

        if location(i) == 1
            title(sprintf('$\\beta =  %g^\\circ$', pitch(j)), 'interpreter', 'latex', 'fontsize', 12)
        end
        view(2)
        caxis([0.2, 1.2])
    end

    if location(i) == 1
        cbar = colorbar('northoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.39;
        colorbarpos(2) = 0.955;
        cbar.Label.VerticalAlignment = 'baseline';
        cbar.Label.Position = [0.0 0.2];
        ylabel(cbar,'$u/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
        set(cbar,'Position',colorbarpos);
        caxis([0.2, 1.2])
    end

    txt = {sprintf('X/L = %g', location(i))};
    text(1.6, 0, 50, txt, 'FontSize', 12, 'interpreter', 'latex')

end
xlabel(tcl, 'Y/D', 'FontSize', 12, 'interpreter', 'latex');
ylabel(tcl, 'Z/D', 'FontSize', 12, 'interpreter', 'latex');

% saveas(VelocityContour, sprintf(append(path_name,'vel_contour_characteristic_L')), 'png');