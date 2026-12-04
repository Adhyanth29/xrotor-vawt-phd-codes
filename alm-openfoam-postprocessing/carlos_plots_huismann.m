% carlos_plots_huismann.m - reads time-averaged velocity samples (called 'Huismann RAW velocity data' in the
% original section title; who or what 'Huismann' is, is not documented) on ten cross-stream planes and plots contours
% of the streamwise velocity U/U_inf with in-plane (V,W) vectors.
% The case folder 'TP-10x3_floor_H0.7D' and D = 160 m, U = 10 m/s match the wind-farm H-Rotor of the JRSE 2026
% paper (Huang's 8 MW H-Rotor, D = 160 m, rotor centre ~0.7D above the ground, U_ref = 10 m/s); 'P-10x3' is
% read here as pitch -10 deg on three turbines - this is an interpretation of the folder name, not stated in
% the code. Output folder 'figures_carlos' suggests the plots were made for C. Simao Ferreira. Not linked to a
% publication (internal analysis); the similarity to the JRSE 2026 set-up rests on the parameters only.
% Inputs : TP-10x3_floor_H0.7D/UMean_planeX<i>.txt, i = 1..10, columns [X Y Z U V W] (lengths in m,
%          velocities in m/s; plane i is labelled X/D = i in the titles). colour.mat (struct 'colour' of RGB
%          triplets) must be on the MATLAB path.
% Outputs: figures_carlos/Vertical_Ind_Contour_P-10x3_X<i>.png (300 dpi), one per plane.
% Coordinates: Y lateral, Z vertical, both relative to the rotor centre (the rotor outline is drawn as the
% square |Y|,|Z| <= D/2); the lower plot limit Z/D = -0.7 corresponds to the ground ('floor').
%% Code to read Huismann RAW velocity data

% Read each plane file and build scattered interpolants U(Y,Z), V(Y,Z), W(Y,Z) so the unstructured
% samples can be evaluated on a regular grid. huismann(i) holds plane i.
for i = 1:10
    filename = sprintf('TP-10x3_floor_H0.7D/UMean_planeX%g.txt',i);
    DataFloat = readmatrix(filename);  % N x 6 array [X Y Z U V W]
    huismann(i).X = DataFloat(:,1);
    huismann(i).Y = DataFloat(:,2);
    huismann(i).Z = DataFloat(:,3);
    huismann(i).U = DataFloat(:,4);
    huismann(i).V = DataFloat(:,5);
    huismann(i).W = DataFloat(:,6);
    
    huismann(i).F_u = scatteredInterpolant(huismann(i).Y, huismann(i).Z, huismann(i).U);
    huismann(i).F_v = scatteredInterpolant(huismann(i).Y, huismann(i).Z, huismann(i).V);
    huismann(i).F_w = scatteredInterpolant(huismann(i).Y, huismann(i).Z, huismann(i).W);
    
end

%% Velocity contours constants
% Normalisation constants: D = rotor diameter [m], U = reference (freestream) velocity [m/s].

D = 160;  % rotor diameter [m]
U = 10;  % freestream / reference velocity [m/s]
load colour  % loads struct 'colour' (named RGB colours) from colour.mat

%% New meshgrid
% Regular evaluation grid over -1.5D..1.5D in Y and Z with 0.75 m spacing (for the contour surface).

yq = -1.5*D: 0.75 :1.5*D;
zq = -1.5*D: 0.75 :1.5*D;
[yq, zq] = meshgrid(yq, zq);

% Coarser grid (20 m spacing) for the in-plane velocity vectors.
%Mesh grid for quiver plots
y_quiver = -1.5*D: 20: 1.5*D;
z_quiver = -1.5*D: 20: 1.5*D;
[y_quiver, z_quiver] = meshgrid(y_quiver, z_quiver);

%% New interpolated values
% Interpolate U, V, W onto the contour grid and V, W onto the vector grid.

for i = 1:10
    huismann(i).uq = huismann(i).F_u(yq, zq);
    huismann(i).vq = huismann(i).F_v(yq, zq);
    huismann(i).wq = huismann(i).F_w(yq, zq);
    
    huismann(i).v_quiver = huismann(i).F_v(y_quiver, z_quiver);
    huismann(i).w_quiver = huismann(i).F_w(y_quiver, z_quiver);
end


%% Streamwise velocity contour plots
% One figure per plane: filled surface of U/U_inf viewed from the top (view(2)), black square = rotor
% frontal area outline (|Y|,|Z| <= 0.5D), grey arrows = in-plane velocity (V,W)/U_inf scaled by 75.
% Lines and arrows are placed at height 10 so they lie above the surface in the 2D view.

for i = 1:10

VelocityContour = figure('renderer', 'OpenGL');
colormap(jet(9))  % 9 discrete colour levels


surf(yq/D, zq/D, huismann(i).uq/U, 'edgealpha', 0);  % U/U_inf over (Y/D, Z/D); edgealpha 0 hides mesh lines
xlim([-1.5, 1.5])
ylim([-0.7, 1.5])  % Z/D = -0.7 is the ground for this case
hold on

plot3([-0.5, -0.5, 0.5, 0.5, -0.5],[-0.5, 0.5, 0.5, -0.5, -0.5], 10*[1,1,1,1,1], 'k', 'LineWidth', 1.5)  % rotor frontal-area outline (square of side D for an AR = 1 H-Rotor)
quiver3(y_quiver/D, z_quiver/D, 10*ones(length(z_quiver)), huismann(i).v_quiver/U, huismann(i).w_quiver/U, 5*zeros(length(huismann(i).v_quiver/U)), 75, 'color', colour.grey)  % in-plane (V,W) vectors normalised by U_inf; arrow scale factor 75; third component set to zero
% contour3(yq/D, zq/D, huismann(i).uq/U, [1 1], '--', 'color', colour.sea_blue, 'LineWidth',1.5)

xlabel('Y/D [-]')
ylabel('Z/D [-]')
xticks([-1.5:0.5:1.5])
yticks([-0.7:0.5:1.5])
title(sprintf('X/D = %g',i), 'fontsize', 11)
view(2)
caxis([0.2, 1.1])  % colour range of U/U_inf

cbar = colorbar('eastoutside');
ylabel(cbar,'$U/U_{\infty} [-]$', 'interpreter', 'latex', 'FontSize', 14)
caxis([0.2, 1.1])
daspect([1 1 1])
exportgraphics(VelocityContour, sprintf('figures_carlos/Vertical_Ind_Contour_P-10x3_X%g.png',i),'Resolution',300);
end