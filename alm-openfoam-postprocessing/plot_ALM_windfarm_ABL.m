% =====================================================================================================
% plot_ALM_windfarm_ABL.m
% PURPOSE: main wake post-processing and figure script of A. Giri Ajay, D. De Tavernier, 'Enhancing wake
% recovery in vertical-axis wind farms through blade pitching', J. Renewable Sustainable Energy 18,
% 033302 (2026), doi:10.1063/5.0315056 (JRSE 2026). Sheared-inflow (ABL) cases: three synchronous
% H-Rotors T1, T2, T3 in line at X/D = 0, 5, 10 (Huang's 8 MW H-Rotor: D = 160 m, AR = 1, 3 blades,
% c = 4 m, NACA0021, rotor centre 110 m above ground), cyclic lateral boundaries at Y = +-1.5D
% (= infinite neighbouring rows at 3D lateral spacing), log-law inlet (z0 = 1e-4 m, U_ref = 10 m/s at the
% rotor centre, TI = 8 %), lambda = 4.5 for T1 and the same RPM for T2, T3, collective pitch
% beta = -10, 0, +10 deg; turbinesFoam ALM in OpenFOAM v2306, URANS pimpleFoam with k-epsilon.
%
% PAPER FIGURES produced here (files written to figures_farm/, which must exist):
%   Fig. 1   farm_setup_illustration.pdf    domain, refinement zones, rotors, inlet profile sketch
%   Fig. 2   isometric_vel_contour.pdf      u/U_inf on YZ planes X/D = 2, 4, 7, 9, 12, 14
%   Fig. 3   isometric_vort_contour.pdf     omega_x D/U_inf on the same planes
%   Fig. 4   wake_center_deflection.eps     wake-centre deflection y_c/D, z_c/D vs X/D (Eq. 2)
%   Fig. 5   available_power_lateral.eps    C_AP vs lateral offset y0/D at X/D = 3, 8, 13 (Eq. 3)
%   Fig. 6   schematic_flux_integration.pdf control surfaces S1-S4 of the MKE flux analysis
%   Fig. 7   flux_line_integration.eps      line-integrated advective MKE flux vs X/D (Eqs. 4-5)
%   Fig. 8   Reynolds_line_integration.eps  line-integrated turbulent (Reynolds-stress) MKE flux
%   Fig. 12  isometric_TI_contour.pdf       turbulence intensity (Appendix A)
%   Not in the paper: available_power_inline.eps (C_AP of an in-line HDT vs X/D) and the on-screen 2D
%   contour figures (u, v, omega_x per plane). Figs. 9-11 and 13 come from
%   plot_ALM_windfarm_rotor_performance.m.
%
% INPUTS (folder data_structures_farm/, created by create_data_structures_ALM_wind_farm_H_rotor_ABL.m from
% ParaView CSV exports of the cases Improved_H_rotor_3xinf_5Dx3D_pitch<beta>_ABL):
%   h_abl(i,j)  cross-stream YZ planes; i -> location(i) = X/D = 0..20 measured from T1, j -> pitch(j).
%               Fields: uq, vq, wq = time-averaged u, v, w [m/s] on (yq_h_abl, zq_h_abl); vortq =
%               omega_x = dw/dy - dv/dz [1/s]; kq = modelled TKE k of the k-epsilon model [m^2/s^2];
%               v_quiver, w_quiver = v, w on the coarse arrow grid (y_quiver_h_abl, z_quiver_h_abl).
%   yq_h_abl, zq_h_abl  meshgrid [m]: Y in [-1.5D, 1.5D], Z in [0, 2.5D], spacing 0.005D. Z = 0 is the
%               ground; the rotor spans Z = 30..190 m (centre 110 m); Y = 0 is the rotor axis.
%   h_abl_lat(i,j)  XZ planes at Y/D = -0.5 (i = 1, leeward rotor edge = surface S1) and Y/D = +0.5
%               (i = 2, windward edge = S3), on (xq_lateral, zq_lateral): X -1.5D..15D (step 0.05D).
%   h_abl_ver(i,j)  XY planes at Z = 30 m (i = 1, lower blade tips = S2) and Z = 190 m (i = 2, upper
%               tips = S4), on (xq_vertical, yq_vertical). The lat/ver structs also hold
%               uqPrime2MeanXY/XZ = OpenFOAM fieldAverage UPrime2Mean components <u'v'>, <u'w'> [m^2/s^2].
%   Also loaded but not used: the uniform-inflow grids yq_h, zq_h, y_quiver_h, z_quiver_h.
%   colour.mat, tud.mat (colour structs) and COLORMAP_HOT_COLD.mat must be on the MATLAB path.
% COORDINATES: X streamwise, Y lateral (Y > 0 windward, Y < 0 leeward), Z vertical from the ground.
% Lengths normalised by D, velocities by U_inf = U_ref = 10 m/s (inflow at the rotor-centre height).
% DEPENDENCIES: create_HVAWT_3D_new.m (rotor drawing; reads NACA0021.csv), coolwarm.m, brewermap.m,
% tightfig.m (MATLAB File Exchange, not included in this folder), calculate_wake_center.m,
% calculate_available_power.m, calculate_flux_kinetic_energy_farm.m, calculate_flux_Reynolds_stresses_farm.m.
% NOTE: the sections '%% Streamwise momentum budget' and '%% Plots for momentum budgets' are legacy
% X-Rotor code (x, yq, zq undefined here) and stop with an error if run; skip them.
% HOW TO RUN: from this folder, section by section (Ctrl+Enter).
% =====================================================================================================
%% Code to plot the results of ALM for VAWT wakes X vs H - FULL SIZE ROTORS
clear all

%% Colour scheme
% Colour structs colour and tud (hex/RGB codes) and the diverging RGB table COLORMAP_HOT_COLD
% (contains a pure-white entry; coolwarm.m places that white at a chosen data value).
% Loading colour scheme
load colour
load tud
load COLORMAP_HOT_COLD.mat
hot_cold  = COLORMAP_HOT_COLD;
clear COLORMAP_HOT_COLD
% Rest of the colours are loaded through brewermap.m

%% Loading the data set - true set
% YZ-plane data of the ABL farm cases (struct h_abl) and their interpolation / arrow grids.
% The uniform-inflow grids (yq_h, ...) are loaded as well but not used below.

% load data_structures_farm/h
load data_structures_farm/h_abl
load data_structures_farm/y_quiver_h_abl
load data_structures_farm/yq_h_abl
load data_structures_farm/z_quiver_h_abl
load data_structures_farm/zq_h_abl
load data_structures_farm/y_quiver_h
load data_structures_farm/yq_h
load data_structures_farm/z_quiver_h
load data_structures_farm/zq_h


%% Loading the data set for the lateral and vertical planes
% XZ planes at the lateral rotor edges (h_abl_lat, surfaces S1/S3) and XY planes at the blade-tip
% heights (h_abl_ver, surfaces S2/S4) with their meshgrids [m], for the MKE flux analysis.

load data_structures_farm/h_abl_lat.mat
load data_structures_farm/h_abl_ver.mat
load data_structures_farm/yq_vertical.mat
load data_structures_farm/zq_lateral.mat
load data_structures_farm/xq_lateral.mat
load data_structures_farm/xq_vertical.mat

%% Variables
% Rotor geometry and operating point (JRSE 2026 Sec. II A).
D = 160;  % rotor diameter D [m]
AR = 1;  % aspect ratio AR = H/D [-]
H = AR*D;  % blade span = rotor height H [m]
A = H*D;  % rotor frontal (projected) area A = H*D [m^2]
L = sqrt(A);  % momentum length scale L = sqrt(A) [m] (= D since AR = 1)
U = 10;  % reference velocity U_inf = U_ref at the rotor-centre height (110 m) [m/s]
tsr = 4.5;   % tip-speed ratio lambda = omega*R/U_inf of T1 [-]; T2, T3 run at the same RPM

chord = 4;  % blade chord c [m]

location = 0:20;  % X/D of the YZ planes (from T1), index i of h_abl(i,j) [-]
pitch = -10:10:10;  % blade pitch offsets beta [deg], index j of h_abl(i,j)

tower_height = 150;  % tower height, only for drawing the rotors [m]
tower_diameter = 5;  % tower diameter, only for drawing [m]

%% Create the illustration for the boundary conditions and setup
% -----------------------------------------------------------------------------------------------
% Fig. 1 of JRSE 2026: 3D sketch of the computational domain (X/D -5..25, Y/D -1.5..1.5 with cyclic
% sides, Z/D 0..5), the rotors T1-T3 at X/D = 0, 5, 10 (drawn at beta = 0), the two mesh-refinement
% boxes and a sketch of the log-law inlet profile.
% -----------------------------------------------------------------------------------------------
FarmLayoutIllustration = figure('position',[200,200,850,450],'renderer','OpenGL');
% Create turbine geometry
j = 2;      % pitch index 2 -> beta = 0 deg
h_rotor = create_HVAWT_3D_new(tower_height, tower_diameter, D, 0, "NACA0021.csv", chord, H, pitch(j));  % rotor surface geometry [m] at azimuth 0 and pitch beta

% Draw turbines
hold on
% turbine drawing code here (unchanged, but prefix each surf with ax(j))
% e.g., surf(ax(j), h_rotor.tower.x/D, ...)

% Rotor surfaces (tower, 6 struts, 3 blades) from create_HVAWT_3D_new, normalised by D. T2 and T3
% are the same geometry shifted by 5D and 10D in X.
%H-Rotor 1st turbine
transpareny = 1;  % face transparency of the rotor surfaces
rotor_colour = 'k';
surf(h_rotor.tower.x/D,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)             
daspect([1 1 1])
surf(h_rotor.strut1.x/D,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut2.x/D,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut3.x/D,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut4.x/D,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut5.x/D,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut6.x/D,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade1.x/D,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade2.x/D,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade3.x/D,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)

%H-Rotor 2nd turbine
surf(h_rotor.tower.x/D + 5,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny) %Tower
surf(h_rotor.strut1.x/D + 5,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut2.x/D + 5,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut3.x/D + 5,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut4.x/D + 5,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut5.x/D + 5,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut6.x/D + 5,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)

surf(h_rotor.blade1.x/D + 5,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade2.x/D + 5,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade3.x/D + 5,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)

%H-Rotor 3rd turbine
surf(h_rotor.tower.x/D + 10,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)
surf(h_rotor.strut1.x/D + 10,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut2.x/D + 10,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut3.x/D + 10,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut4.x/D + 10,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut5.x/D + 10,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut6.x/D + 10,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade1.x/D + 10,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade2.x/D + 10,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade3.x/D + 10,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)

grid on
box off
axis on

% Ground patch drawn larger than the domain (visual only); corner coordinates in m.
%Define the ground plane
% Assuming the ground spans from x/D = -2 to 15 and y/D = -1.5 to 1.5
x_range = [-5 25];  % [X/D]
y_range = [-5 5];  % [Y/D]
z_level = 0;  % Ground is flat at Z = 0

Ground = D*[x_range(1) x_range(2) x_range(2) x_range(1);  % X coordinates
          y_range(1) y_range(1) y_range(2) y_range(2);  % Y coordinates
          z_level    z_level    z_level    z_level];   % Z coordinates

% Surface
fill3(Ground(1,:)/D, Ground(2,:)/D, Ground(3,:)/D, 'k', ...
    FaceColor=tud.grey, FaceAlpha=0.2, LineStyle='--')


% Outline of the simulated domain [in D]: X -5..25, Y -1.5..1.5 (cyclic sides), Z 0..5.
% Domain1..4 are the bottom, the two side faces and the top as closed polylines [m].
%Define the simulated domain

x_domain = [-5 25];  % domain extent [X/D]
y_domain = [-1.5 1.5];  % domain extent [Y/D], cyclic sides
z_domain = [0 5];  % Ground is flat at Z = 0  % domain extent [Z/D]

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

% Mesh-refinement boxes: cyan 'super refined' box = Zone 2 of the paper (cell size D/40), magenta
% box = Zone 1 (D/20). NOTE: the limits drawn here (Zone 2: X/D -1.5..15, Z/D 0..3; Zone 1:
% X/D -1.5..19, Z/D 0..5) are a schematic representation for Fig. 1; the extents quoted in Sec. II B of the paper
% (Zone 2 -1.5D..1.5D, Zone 1 -1.5D..11D) are the accurate values (author-confirmed).
%Draw the super refined region

% Box limits
x_min = -1.5;  x_max = 15;   % X/D range
y_min = -1.5; y_max =  1.5;   % Y/D range
z_min = 0;  z_max =  3;   % Z/D range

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
x_min = -1.5;  x_max = 19;   % X/D range
y_min = -1.5; y_max =  1.5;   % Y/D range
z_min = 0;  z_max =  5;   % Z/D range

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
text(-7, -1.2, 3, 'Inlet',Interpreter='latex', FontSize=12);
text(10, 0, 5.2, 'Top',Interpreter='latex', FontSize=12);
text(22, 0.5, 0, 'Ground',Interpreter='latex', FontSize=12);
text(22, 1.5, 2.5, 'Sides',Interpreter='latex', FontSize=12);
text(25, 1.3, 2.5, 'Outlet',Interpreter='latex', FontSize=12);
text(17, 0, 2.5, 'Zone 1',Interpreter='latex', FontSize=12, Color='m');
text(14, 0, 1.7, 'Zone 2',Interpreter='latex', FontSize=12, Color=colour.pastel_blue, FontWeight='bold');
text(1, 1.3, 1, 'T1',Interpreter='latex', FontSize=12);
text(6, 1.3, 1, 'T2',Interpreter='latex', FontSize=12);
text(11, 1.3, 1, 'T3',Interpreter='latex', FontSize=12);


% Sketch of the log-law inlet profile U(z) = (u*/kappa) ln((z + z0)/z0), with the friction velocity
% u* = U_inf kappa / ln((z_ref + z0)/z0) so that U(z_ref) = U_inf at the rotor-centre height.
% Here z, z_ref and z0 are in units of D, so z0 = 1e-4 corresponds to 1e-4*D = 0.016 m, not the
% 1e-4 m of the simulation. Illustration only (scaled by 'scale'); not used in any computation.
%Show logarithmic velocity at the inlet
% Parameters for the log-law
z_ref = 110/160;  % rotor-centre height z_ref = 110 m in units of D
kappa = 0.41;        % von Kármán constant  % von Karman constant kappa [-]
z0 = 0.0001;           % roughness length  % roughness length (here in units of D, see above)

% Height range
z = linspace(0.01, 5, 100);  % avoid z = 0 for log  % heights Z/D for the sketch

% Logarithmic velocity profile
u_star = U*kappa/(log((z_ref + z0)/z0));  % friction velocity u* [m/s]
U_abl = (u_star / kappa) .* log((z + z0) / z0);  % log-law velocity U(z) [m/s]

% X and Y coordinates for the inlet face
x_inlet = -5*ones(size(z));   % inlet at X/D = 0
y_inlet = -1.5*ones(size(z));  % position along inlet line

% Optionally scale horizontally to show velocity visually
scale = 0.2; % scaling factor for visual effect  % plot scaling [D per m/s]
plot3(U_abl * scale - 5, y_inlet, z, 'color', colour.pastel_blue, 'LineWidth', 1.5)
plot3(U_abl * scale - 5, y_inlet + 3, z, 'color', colour.pastel_blue, 'LineWidth', 1.5)
plot3(ones(size(z)).*U_abl(end) * scale - 5, linspace(-1.5, 1.5, 100), ones(size(z)).*z(end), 'color', colour.pastel_blue, 'LineWidth', 1.5)
text(-4, 1.6, 6, '$U_{ABL}$',Interpreter='latex', FontSize=12, color = colour.pastel_blue);


xlim([-5 25])
ylim([-1.5 1.5])
yticks([-3:1.5:3])
zlim([0 5.01])
zticks([0:2.5:5])
view([-4 -4.5 2.5])

xlabel('$X/D$ [-]', Interpreter='latex');
ylabel('$Y/D$ [-]', Interpreter='latex');
zlabel('$Z/D$ [-]', Interpreter='latex');

% Export Fig. 1.
exportgraphics(FarmLayoutIllustration, sprintf('figures_farm/farm_setup_illustration.pdf'), 'Resolution', 600);
%% Streamwise velocity contour plots - ABL
% -----------------------------------------------------------------------------------------------
% On-screen check (2D version of the Fig. 2 planes): u/U_inf on the YZ planes X/D = 2, 4 (behind T1),
% 7, 9 (behind T2), 12, 14 (behind T3) for pitch case j. Dashed box: rotor projected area
% (Y/D = +-0.5, Z = 30..190 m). Arrows: in-plane (v, w)/U_inf; AutoScale is off, so the arrows are
% drawn unscaled (length = (v, w)/U_inf in axis units of D) and the scale argument 0.5 should have
% no effect. Black line: iso-line u/U_inf = 0.95 (visual wake boundary).
% -----------------------------------------------------------------------------------------------

j = 3;  % pitch index: 1 -> beta = -10, 2 -> 0, 3 -> +10 deg
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];  % plane indices i of X/D = 2, 4, 7, 9, 12, 14

VelocityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(jet(9))
tcl = tiledlayout(2, 3, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];  % puts the two planes behind each turbine in one column
count = 0;
for i = spacing
    count = count + 1;
    nexttile(tileOrder(count))
    surf(yq_h_abl/D, zq_h_abl/D, h_abl(i,j).uq/U, 'edgealpha', 0);  % u/U_inf; Y/D from the rotor axis, Z/D from the ground
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)  % rotor projected area: Y/D = +-0.5, Z = 30..190 m (drawn at height 10)
    quiver3(y_quiver_h_abl/D, z_quiver_h_abl/D, 10*ones(size(z_quiver_h_abl(:,:))), h_abl(i,j).v_quiver/U, h_abl(i,j).w_quiver/U, 10*zeros(size(h_abl(i,j).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h_abl/D, zq_h_abl/D, h_abl(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)  % wake boundary: iso-line u/U_inf = 0.95
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    title(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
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

%% Lateral velocity contour plots - ABL
% -----------------------------------------------------------------------------------------------
% On-screen check: lateral velocity v/U_inf on the same six YZ planes for pitch case j.
% -----------------------------------------------------------------------------------------------

j = 3;  % pitch index (3 -> beta = +10 deg)
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];

VelocityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))
tcl = tiledlayout(2, 3, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];
count = 0;
for i = spacing
    count = count + 1;
    nexttile(tileOrder(count))
    surf(yq_h_abl/D, zq_h_abl/D, h_abl(i,j).vq/U, 'edgealpha', 0);  % v/U_inf
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h_abl/D, z_quiver_h_abl/D, 10*ones(size(z_quiver_h_abl(:,:))), h_abl(i,j).v_quiver/U, h_abl(i,j).w_quiver/U, 10*zeros(size(h_abl(i,j).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h_abl/D, zq_h_abl/D, h_abl(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    title(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([-1, 1])
    daspect([1 1 1])
end



xlabel(tcl, 'Y/D [-]')
ylabel(tcl, 'Z/D [-]')

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
% colorbarpos=cbar.Position;
cbar.Layout.Tile = 'east';
ylabel(cbar,'Lateral velocity $v/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 14)
% set(cbar,'Position',colorbarpos);
caxis([-1, 1])
% saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');



%% Streamwise vorticity contours - ABL
% -----------------------------------------------------------------------------------------------
% On-screen check (2D version of Fig. 3): omega_x D/U_inf on the same six YZ planes, pitch case j.
% -----------------------------------------------------------------------------------------------
j = 1;  % pitch index (1 -> beta = -10 deg)
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];

VorticityContour = figure('position',[200,200,1050,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))
tcl = tiledlayout(2, 3, TileSpacing='tight', Padding='tight');
tileOrder = [1, 4, 2, 5, 3, 6];
count = 0;
for i = spacing
    count = count + 1;
    nexttile(tileOrder(count))
    surf(yq_h_abl/D, zq_h_abl/D, h_abl(i,j).vortq/U*D, 'edgealpha', 0);  % omega_x*D/U_inf [-]
    xlim([-1.5, 1.5])
    ylim([0, 2.5])
    hold on
    
    plot3([-0.5, -0.5, 0.5, 0.5, -0.5],AR*[30, 190, 190, 30, 30]/D, 10*[1,1,1,1,1], '--k', 'LineWidth',2)
    quiver3(y_quiver_h_abl/D, z_quiver_h_abl/D, 10*ones(size(z_quiver_h_abl(:,:))), h_abl(i,j).v_quiver/U, h_abl(i,j).w_quiver/U, 10*zeros(size(h_abl(i,j).v_quiver)), 0.5, 'color', colour.grey, AutoScale='off')
    contour3(yq_h_abl/D, zq_h_abl/D, h_abl(i,j).uq/U, [0.95 0.95], 'color', 'k', 'LineWidth',1)
    
    xticks([-1.5:0.5:1.5])
    yticks([0:0.35:1.5])
    title(sprintf('$X/D =  %g$', location(i)), 'interpreter', 'latex', 'fontsize', 14)
    view(2)
    caxis([-1.5, 1.5])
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
caxis([-1.5, 1.5])
% saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');


%% Isometric Velocity contour - wind farm
% -----------------------------------------------------------------------------------------------
% Fig. 2 of JRSE 2026: isometric view of u/U_inf on the YZ planes X/D = 2, 4, 7, 9, 12, 14, one
% manually placed axes per pitch case (top to bottom beta = -10, 0, +10 deg), with the three rotors
% (semi-transparent) and the rotor projected area (dashed) at each plane. Diverging colour map with
% white at u/U_inf = 1 (coolwarm.m); the streamwise axis is compressed (daspect 0.65).
% -----------------------------------------------------------------------------------------------
IsometricVelocityContour = figure('position', [100, 100, 950, 800], 'renderer','OpenGL');

% Define vertical positions manually (closer stacking) [left bottom width
% height]
ax_pos = [
    0.08 0.68 0.80 0.30;
    0.08 0.50 0.80 0.30;
    0.08 0.32 0.80 0.30;
];
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];  % plane indices of X/D = 2, 4, 7, 9, 12, 14

% Ground patch [in D for X, Y]. NOTE: fill3 below plots Ground(2,:) without dividing by D, so the
% patch extends to Y = +-240 and is clipped at the axis limits Y/D = +-1.5; visually equivalent.
%Define the ground plane
% Assuming the ground spans from x/D = -2 to 15 and y/D = -1.5 to 1.5
x_range = [-2 15];
y_range = [-1.5 1.5];
z_level = 0;  % Ground is flat at Z = 0

Ground = D*[x_range(1) x_range(2) x_range(2) x_range(1);  % X coordinates
          y_range(1) y_range(1) y_range(2) y_range(2);  % Y coordinates
          z_level    z_level    z_level    z_level];   % Z coordinates


for j = 1:3
    % Create manually placed axes
    ax(j) = axes('Position', ax_pos(j,:));
    % Set colourmap
    a = 35;  % number of colours
    colour_range = [0.3, 1.2];  % colour limits of u/U_inf
    cmp = coolwarm(hot_cold, a, 1, colour_range);  % diverging map with white at u/U_inf = 1
    colormap(ax(j), cmp)
    
    % Create turbine geometry
    h_rotor = create_HVAWT_3D_new(tower_height, tower_diameter, D, 0, "NACA0021.csv", chord, H, pitch(j));  % rotor drawn with the blades at pitch(j)
        
    % Draw turbines
    hold(ax(j), 'on')
    % turbine drawing code here (unchanged, but prefix each surf with ax(j))
    % e.g., surf(ax(j), h_rotor.tower.x/D, ...)

    %H-Rotor 1st turbine
    transpareny = 0.5;  % face transparency of the rotors
    rotor_colour = 'k';
    surf(ax(j),h_rotor.tower.x/D,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny)             
    daspect(ax(j), [0.65 1 1])
    surf(ax(j),h_rotor.strut1.x/D,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade1.x/D,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    %H-Rotor 2nd turbine
    surf(ax(j),h_rotor.tower.x/D + 5,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny) %Tower
    surf(ax(j),h_rotor.strut1.x/D + 5,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D + 5,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D + 5,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D + 5,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D + 5,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D + 5,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    surf(ax(j),h_rotor.blade1.x/D + 5,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D + 5,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D + 5,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    %H-Rotor 3rd turbine
    surf(ax(j),h_rotor.tower.x/D + 10,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut1.x/D + 10,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D + 10,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D + 10,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D + 10,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D + 10,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D + 10,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    surf(ax(j),h_rotor.blade1.x/D + 10,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D + 10,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D + 10,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    for i = spacing
        norm_vel = h_abl(i,j).uq/U;  % u/U_inf on plane i
        surf(ax(j), ones(size(yq_h_abl)).*location(i), yq_h_abl/D, zq_h_abl/D, norm_vel, 'edgealpha', 0);  % plane placed at X/D = location(i)
        ylim(ax(j), [-1.5,1.5])
        zlim(ax(j), [0,2.5])
        % daspect([0.5 1 1])
        plot3(ax(j), [location(i), location(i), location(i), location(i), location(i)], ...
            [-0.5, -0.5, 0.5, 0.5, -0.5], AR*[30, 190, 190, 30, 30]/D, '--k', 'LineWidth',1.25)
    end
    
    % Surface
    fill3(ax(j), Ground(1,:)/D, Ground(2,:), Ground(3,:), 'k', ...
        FaceColor=tud.grey, FaceAlpha=0.2, LineStyle='--')
    
       
    if j == 3
        xlabel(ax(3), '$X/D$ [-]', Interpreter='latex')
        y_label_pos = ylabel(ax(3), '$Y/D$ [-]', Interpreter='latex');
        y_label_pos.Position = [14.5, 0.48, -0.5];  % manual Y-label position (data units)
    end
    if j==2
        zlabel(ax(2), '$Z/D$ [-]', Interpreter='latex')
    end
    
    %Labelling the tiles
    text(ax(j), -0.7, -1.2, 2.7, sprintf('\\textbf{$\\beta$ = %g $^\\circ$}',pitch(j)), Interpreter='latex', FontSize=11, Rotation=20)  % panel label with beta
    xlim(ax(j), [-0.5, 14])
    xticks(ax(j), 0:1:14)
    if j ~=3
        xticklabels("")
    end
    yticks(ax(j), -1:1:1)
    zticks(ax(j), 0:1:2.5)
    caxis(ax(j), colour_range)
    daspect(ax(j), [0.65 1 1])  % compress the streamwise axis
    view(ax(j), [4 -4.5 2.5])
    grid(ax(j), 'on')
end

% Add a colorbar next to all axes
cbar = colorbar('position',[0.78, 0.32, 0.02, 0.675]);
ylabel(cbar, '$\bar{u}/U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
caxis(colour_range)
IsometricVelocityContour = tightfig(IsometricVelocityContour);  % tightfig (File Exchange) removes white space

exportgraphics(IsometricVelocityContour, sprintf('figures_farm/isometric_vel_contour.pdf'), 'Resolution', 600);

%% Isometric vorticity contour - wind farm
% -----------------------------------------------------------------------------------------------
% Fig. 3 of JRSE 2026: as Fig. 2 but normalised streamwise vorticity omega_x D/U_inf; values with
% |omega_x D/U_inf| < 0.015 are blanked (NaN) to improve visibility, as stated in the caption.
% -----------------------------------------------------------------------------------------------
IsometricVorticityContour = figure('position', [100, 100, 950, 800], 'renderer','OpenGL');

% Define vertical positions manually (closer stacking) [left bottom width
% height]
ax_pos = [
    0.08 0.68 0.80 0.30;
    0.08 0.50 0.80 0.30;
    0.08 0.32 0.80 0.30;
];
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];

%Define the ground plane
% Assuming the ground spans from x/D = -2 to 15 and y/D = -1.5 to 1.5
x_range = [-2 15];
y_range = [-1.5 1.5];
z_level = 0;  % Ground is flat at Z = 0

Ground = D*[x_range(1) x_range(2) x_range(2) x_range(1);  % X coordinates
          y_range(1) y_range(1) y_range(2) y_range(2);  % Y coordinates
          z_level    z_level    z_level    z_level];   % Z coordinates

%Set colourmap
a = 45;  % number of colours
colormap(brewermap(a,'-RdBu'))
colour_range = [-0.8, 0.8];  % colour limits of omega_x D/U_inf

for j = 1:3
    % Create manually placed axes
    ax(j) = axes('Position', ax_pos(j,:));
        
    % Create turbine geometry
    h_rotor = create_HVAWT_3D_new(tower_height, tower_diameter, D, 0, "NACA0021.csv", chord, H, pitch(j));
        
    % Draw turbines
    hold(ax(j), 'on')
    % turbine drawing code here (unchanged, but prefix each surf with ax(j))
    % e.g., surf(ax(j), h_rotor.tower.x/D, ...)

    %H-Rotor 1st turbine
    transpareny = 0.5;
    rotor_colour = 'k';
    surf(ax(j),h_rotor.tower.x/D,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny)             
    daspect(ax(j), [0.65 1 1])
    surf(ax(j),h_rotor.strut1.x/D,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade1.x/D,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    %H-Rotor 2nd turbine
    surf(ax(j),h_rotor.tower.x/D + 5,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny) %Tower
    surf(ax(j),h_rotor.strut1.x/D + 5,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D + 5,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D + 5,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D + 5,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D + 5,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D + 5,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    surf(ax(j),h_rotor.blade1.x/D + 5,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D + 5,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D + 5,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    %H-Rotor 3rd turbine
    surf(ax(j),h_rotor.tower.x/D + 10,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut1.x/D + 10,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D + 10,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D + 10,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D + 10,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D + 10,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D + 10,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    surf(ax(j),h_rotor.blade1.x/D + 10,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D + 10,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D + 10,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    for i = spacing
        norm_vort = h_abl(i,j).vortq/U*D;  % omega_x*D/U_inf [-]
        norm_vort(norm_vort < 0.015 & norm_vort > -0.015) = nan;  % blank weak vorticity |omega_x D/U_inf| < 0.015
        surf(ax(j), ones(size(yq_h_abl)).*location(i), yq_h_abl/D, zq_h_abl/D, norm_vort, 'edgealpha', 0);
        ylim(ax(j), [-1.5,1.5])
        zlim(ax(j), [0,2.5])
        % daspect([0.5 1 1])
        plot3(ax(j), [location(i), location(i), location(i), location(i), location(i)], ...
            [-0.5, -0.5, 0.5, 0.5, -0.5], AR*[30, 190, 190, 30, 30]/D, '--k', 'LineWidth',1.25)
    end
    
    % Surface
    fill3(ax(j), Ground(1,:)/D, Ground(2,:), Ground(3,:), 'k', ...
        FaceColor=tud.grey, FaceAlpha=0.2, LineStyle='--')

    if j == 3
        xlabel(ax(3), '$X/D$ [-]', Interpreter='latex')
        y_label_pos = ylabel(ax(3), '$Y/D$ [-]', Interpreter='latex');
        y_label_pos.Position = [14.5, 0.48, -0.5];
    end
    if j==2
        zlabel(ax(2), '$Z/D$ [-]', Interpreter='latex')
    end
    
    %Labelling the tiles
    text(ax(j), -0.7, -1.2, 2.7, sprintf('\\textbf{$\\beta$ = %g $^\\circ$}',pitch(j)), Interpreter='latex', FontSize=11, Rotation=20)
    xlim(ax(j), [-0.5, 14])
    xticks(ax(j), -1:1:14)
    if j ~=3
        xticklabels("")
    end
    yticks(ax(j), -1:1:1)
    zticks(ax(j), 0:1:2.5)
    caxis(ax(j), colour_range)
    daspect(ax(j), [0.65 1 1])
    view(ax(j), [4 -4.5 2.5])
    grid(ax(j), 'on')
end

% Add a colorbar next to all axes
cbar = colorbar('position',[0.78, 0.32, 0.02, 0.675]);
ylabel(cbar, '$\bar{\omega}_x D /U_{\infty}$ [-]', 'interpreter', 'latex', 'FontSize', 13)
caxis(colour_range)
IsometricVorticityContour = tightfig(IsometricVorticityContour);

exportgraphics(IsometricVorticityContour, sprintf('figures_farm/isometric_vort_contour.pdf'), 'Resolution', 600);

%% Calculate TI
% -----------------------------------------------------------------------------------------------
% Turbulence intensity for Fig. 12 (Appendix A), from the modelled TKE k of the k-epsilon model:
%   TI = 100 * sqrt(2 k) / |U|  [%],  |U| = magnitude of the local time-averaged velocity;
% this is the intended definition for JRSE 2026 Fig. 12 (author-confirmed). (The original inline comment says sqrt(2/3*k);
% plot_ALM_windfarm_single_turbine_tests.m uses sqrt(2/3*k)/U_inf.)
% -----------------------------------------------------------------------------------------------

for i = 1:length(location)
    for j = 1:3
        %Find the mean flow component
        h_abl(i,j).U_mean = sqrt((h_abl(i,j).uq).^2 + (h_abl(i,j).vq).^2 + (h_abl(i,j).wq).^2);  % |U| = sqrt(u^2 + v^2 + w^2) of the time-averaged velocity [m/s]
        
        %Obtaining the turbulence intensity - sqrt(2/3 k) / U_mean
        h_abl(i,j).TI = sqrt(2*h_abl(i,j).kq)./h_abl(i,j).U_mean*100;  % TI [%] = 100*sqrt(2k)/|U| (intended definition, see above)
       
    end
end

%% Isometric TI contour - wind farm
% -----------------------------------------------------------------------------------------------
% Fig. 12 (Appendix A of JRSE 2026): isometric contours of TI [%] on the same planes; TI < 8 %
% (the nominal inlet TI) is blanked, as stated in the caption. The threshold is applied to the
% sqrt(2k)-based TI computed above (definition: see there).
% -----------------------------------------------------------------------------------------------
IsometricTIContour = figure('position', [100, 100, 950, 800], 'renderer','OpenGL');

% Define vertical positions manually (closer stacking) [left bottom width
% height]
ax_pos = [
    0.08 0.68 0.80 0.30;
    0.08 0.50 0.80 0.30;
    0.08 0.32 0.80 0.30;
];
spacing = [find(location == 2), find(location == 4), find(location == 7), find(location == 9), find(location == 12), find(location == 14)];

%Define the ground plane
% Assuming the ground spans from x/D = -2 to 15 and y/D = -1.5 to 1.5
x_range = [-2 15];
y_range = [-1.5 1.5];
z_level = 0;  % Ground is flat at Z = 0

Ground = D*[x_range(1) x_range(2) x_range(2) x_range(1);  % X coordinates
          y_range(1) y_range(1) y_range(2) y_range(2);  % Y coordinates
          z_level    z_level    z_level    z_level];   % Z coordinates

%Set colourmap
a = 30;  % number of colours
colormap(flip(hot(a)))
colour_range = [5, 50];  % colour limits of TI [%]

for j = 1:3

    % Create manually placed axes
    ax(j) = axes('Position', ax_pos(j,:));
    
    % Create turbine geometry
    h_rotor = create_HVAWT_3D_new(tower_height, tower_diameter, D, 0, "NACA0021.csv", chord, H, pitch(j));
        
    % Draw turbines
    hold(ax(j), 'on')
    % turbine drawing code here (unchanged, but prefix each surf with ax(j))
    % e.g., surf(ax(j), h_rotor.tower.x/D, ...)

    %H-Rotor 1st turbine
    transpareny = 0.5;
    rotor_colour = 'k';
    surf(ax(j),h_rotor.tower.x/D,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny)             
    daspect(ax(j), [0.65 1 1])
    surf(ax(j),h_rotor.strut1.x/D,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade1.x/D,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    %H-Rotor 2nd turbine
    surf(ax(j),h_rotor.tower.x/D + 5,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny) %Tower
    surf(ax(j),h_rotor.strut1.x/D + 5,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D + 5,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D + 5,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D + 5,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D + 5,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D + 5,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    surf(ax(j),h_rotor.blade1.x/D + 5,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D + 5,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D + 5,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    %H-Rotor 3rd turbine
    surf(ax(j),h_rotor.tower.x/D + 10,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',0, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut1.x/D + 10,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut2.x/D + 10,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut3.x/D + 10,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut4.x/D + 10,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut5.x/D + 10,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.strut6.x/D + 10,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    surf(ax(j),h_rotor.blade1.x/D + 10,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade2.x/D + 10,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    surf(ax(j),h_rotor.blade3.x/D + 10,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.1, FaceAlpha=transpareny)
    
    for i = spacing
        TI = h_abl(i,j).TI;  % TI [%] on plane i
        TI(TI<8) = nan;  % blank TI < 8 % (inflow level)
        surf(ax(j), ones(size(yq_h_abl)).*location(i), yq_h_abl/D, zq_h_abl/D, TI, 'edgealpha', 0);
        ylim(ax(j), [-1.5,1.5])
        zlim(ax(j), [0,2.5])
        % daspect([0.5 1 1])
        plot3(ax(j), [location(i), location(i), location(i), location(i), location(i)], ...
            [-0.5, -0.5, 0.5, 0.5, -0.5], AR*[30, 190, 190, 30, 30]/D, '--k', 'LineWidth',1.25)
    end
    
    % Surface
    fill3(ax(j), Ground(1,:)/D, Ground(2,:), Ground(3,:), 'k', ...
        FaceColor=tud.grey, FaceAlpha=0.2, LineStyle='--')
    
       
    if j == 3
        xlabel(ax(3), '$X/D$ [-]', Interpreter='latex')
        y_label_pos = ylabel(ax(3), '$Y/D$ [-]', Interpreter='latex');
        y_label_pos.Position = [14.5, 0.48, -0.5];
    end
    if j==2
        zlabel(ax(2), '$Z/D$ [-]', Interpreter='latex')
    end
    
    %Labelling the tiles
    text(ax(j), -0.7, -1.2, 2.7, sprintf('\\textbf{$\\beta$ = %g $^\\circ$}',pitch(j)), Interpreter='latex', FontSize=11, Rotation=20)
    xlim(ax(j), [-0.5, 14])
    xticks(ax(j), 0:1:14)
    if j ~=3
        xticklabels("")
    end
    yticks(ax(j), -1:1:1)
    zticks(ax(j), 0:1:2.5)
    caxis(ax(j), colour_range)
    daspect(ax(j), [0.65 1 1])
    view(ax(j), [4 -4.5 2.5])
    grid(ax(j), 'on')
end

% Add a colorbar next to all axes
cbar = colorbar('position',[0.78, 0.32, 0.02, 0.675]);
ylabel(cbar, '$I_{|U|} [\%]$', 'interpreter', 'latex', 'FontSize', 13)
caxis(colour_range)
IsometricTIContour = tightfig(IsometricTIContour);

exportgraphics(IsometricTIContour, sprintf('figures_farm/isometric_TI_contour.pdf'), 'Resolution', 600);

%% Wake center
% -----------------------------------------------------------------------------------------------
% Wake-centre deflection, Eq. (2) of JRSE 2026, centre-of-mass approach over the whole sampled
% cross-section of each YZ plane (calculate_wake_center.m):
%   y_c = int y dU dy dz / int dU dy dz,   z_c = int z dU dy dz / int dU dy dz,   dU = U_inf - u,
% with negative dU (u > U_inf) set to 0. Stored as h_abl(i,j).wake_center_y / wake_center_z [m];
% y_c is measured from the rotor axis (Y = 0), z_c from the ground (Z = 0).
% With sheared inflow, dU > 0 below hub height even without turbines (and dU is clipped to 0 above it), so the
% inflow shear itself contributes to z_c (pulling it towards the ground), and the background deficit, spread over the
% full 3D width, enters the denominator of y_c. This implementation is the intended one (author-confirmed).
% The comment about the X-Rotor centroid below is a leftover.
% -----------------------------------------------------------------------------------------------
%Calculating centroid of X-Rotor as the Z direction of wake center would be
%offset
h_abl = calculate_wake_center(h_abl, yq_h_abl, zq_h_abl, location, U);  % adds wake_center_y, wake_center_z [m] to every h_abl(i,j)

%% Plots for the wake center deflection
% -----------------------------------------------------------------------------------------------
% Fig. 4 of JRSE 2026: y_c/D (top) and z_c/D (bottom) vs X/D for beta = -10 (orange), 0 (black),
% +10 deg (cyan). Rotor centre: y_c/D = 0 and z_c/D = 110/160 = 0.69 in this (ground-based) Z.
% Sec. III B of the paper quotes z_c/D = 0.5 as the rotor-centre reference (0.5D = 80 m in this ground-based Z);
% the reference as implemented is the intended one (author-confirmed).
% -----------------------------------------------------------------------------------------------
lat_deflection_h = zeros(length(pitch),length(location));  % y_c/D, rows = pitch case, columns = X/D
ax_deflection_h = zeros(length(pitch),length(location));  % z_c/D, rows = pitch case, columns = X/D


for j = 1:3
    for i = 1:length(location) %Corresponds to X/D = 0 to 20
        % if (i == find(location == 0) || i == find(location == 5) || i == find(location == 10))
        %     lat_deflection_h(j,i) = nan;
        %     ax_deflection_h(j,i) = nan;
        % else
            lat_deflection_h(j,i) = h_abl(i,j).wake_center_y/D;
            ax_deflection_h(j,i) = h_abl(i,j).wake_center_z/D;
        % end
    end
end

WakeDeflection = figure('Position',[50,50,900,700],'renderer','painters'); 
tcl = tiledlayout(2,1, 'TileSpacing', 'tight');

ax1 = nexttile(tcl);
%Plots the lateral deflection
%H-Rotor
plot(location, lat_deflection_h(1,:), 'sq-', 'MarkerFaceColor', colour.orange, 'color', colour.orange, 'DisplayName', 'H  \beta = -10^\circ')
hold on
plot(location, lat_deflection_h(2,:), 'sq-', 'MarkerFaceColor', 'k', 'color', 'k', 'DisplayName', 'H \beta = 0^\circ')
plot(location, lat_deflection_h(3,:), 'sq-', 'MarkerFaceColor', colour.cyan, 'color', colour.cyan, 'DisplayName', 'H  \beta = 10^\circ')

% %Plotting the turbine locations differently
% for i = find(location == 0):5:find(location == 10)
%     plot(location(i), lat_deflection_h(1,i), 'sq',  'color', colour.orange, 'DisplayName', 'H  \beta = -10^\circ')
%     hold on
%     plot(location(i), lat_deflection_h(2,i), 'sq',  'color', 'k', 'DisplayName', 'H \beta = 0^\circ')
%     plot(location(i), lat_deflection_h(3,i), 'sq',  'color', colour.cyan, 'DisplayName', 'H  \beta = 10^\circ')
% end

xlim([0, 15])
ylim([-0.3, 0.4])
yticks([-0.3:0.1:0.4])
xticks([0:15])
xticklabels("")
ylabel('$y_c/D$ [-]', 'interpreter', 'latex')
grid on


ax2 = nexttile(tcl);
%H-Rotor
plot(location, ax_deflection_h(1,:), 'sq-', 'MarkerFaceColor', colour.orange, 'color', colour.orange, 'DisplayName', '\beta = -10^\circ')
hold on
plot(location, ax_deflection_h(2,:), 'sq-', 'MarkerFaceColor', 'k', 'color', 'k', 'DisplayName', '\beta = 0^\circ')
plot(location, ax_deflection_h(3,:), 'sq-', 'MarkerFaceColor', colour.cyan, 'color', colour.cyan, 'DisplayName', '\beta = 10^\circ')


xlim([0, 15])
xticks([0:15])
ylim([0.3, 0.8])
grid on

xlabel('$X/D$ [-]', 'interpreter', 'latex')
ylabel('$z_c/D$ [-]', 'interpreter', 'latex')

Leg = legend('location', 'southwest' ,'orientation', 'horizontal', 'NumColumns', 3);
exportgraphics(WakeDeflection, sprintf('figures_farm/wake_center_deflection.eps'));

%% Streamwise momentum budget
% -----------------------------------------------------------------------------------------------
% LEGACY (X-Rotor code of the Phys. Fluids 2024 script) - errors here: x, yq, zq are not defined.
% Central-difference gradients du/dy, du/dz for a streamwise momentum budget. Not used in JRSE 2026.
% -----------------------------------------------------------------------------------------------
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
% LEGACY (Phys. Fluids 2024): contours of v du/dy and of the vertical advection term normalised by
% U_inf^2/D for one X-Rotor case; errors here. NOTE: the second plot multiplies du/dz by vq,
% although the colour-bar label reads w du/dz.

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

%% Calculate Available Power
% -----------------------------------------------------------------------------------------------
% Available power of a hypothetical downstream turbine (HDT), Eq. (3) of JRSE 2026:
%   C_AP(x0, y0) = (1/A) int_S (u/U_inf)^3 dy dz,
% S = frontal area of an H-Rotor (width D, Z = 30..190 m) shifted laterally by y0, evaluated on every
% YZ plane and every offset in y_window_h (calculate_available_power.m). There, u is capped at
% U_inf before cubing, and the part of the HDT window outside the sampled cross-section
% (|Y| > 1.5D) is counted as undisturbed flow ((u/U_inf)^3 = 1 per unit area). NOTE: with cyclic
% lateral boundaries the flow beyond |Y| = 1.5D is the periodic copy of the domain, not freestream.
% This only affects offsets |y0| > D, i.e. not the range |y0/D| <= 1 shown in Fig. 5.
% Result: h_abl(i,j).ap(k) = C_AP at offset y_window_h(k).
% -----------------------------------------------------------------------------------------------

% The moving window has specific coordinates of integration H-VAWT
y_window_h = min(yq_h_abl(1,:))/D:0.05:max(yq_h_abl(1,:))/D;  % lateral HDT offsets y0/D from -1.5 to 1.5, step 0.05
y_window_h = y_window_h*D;  % lateral HDT offsets y0 [m]

% HDT window = H-Rotor frontal-area rectangle [m] (the comment 'X-turbine' is a leftover).
%The moving window for the X-turbine 

hrot_y = D*[-0.5, -0.5, 0.5, 0.5, -0.5];  % lateral corners [m]
hrot_z = AR*[30, 190, 190, 30, 30];  % vertical corners: lower/upper blade tips Z = 30, 190 m
area_H = polyarea(hrot_y, hrot_z);  % HDT frontal area [m^2] (= A; not used further)
% Sampled cross-section of the YZ planes [m], used to detect windows extending beyond it.
domain_y = D*[-1.5, -1.5, 1.5, 1.5, -1.5];
domain_z = D*[0, 2.5, 2.5, 0, 0];
domain = polyshape(domain_y, domain_z);
h_abl = calculate_available_power(h_abl, yq_h_abl, zq_h_abl, location, U, hrot_y, hrot_z, domain, y_window_h, A);  % adds ap(k) = C_AP at offset y_window_h(k) to every h_abl(i,j)


%% Plot available power - lateral offset
% -----------------------------------------------------------------------------------------------
% Fig. 5 of JRSE 2026: C_AP vs lateral HDT offset y0/D (positive = windward) at X/D = 3, 8, 13,
% i.e. 3D downstream of T1, T2 and T3. Grey dashed line: HDT in line with the rotors (y0 = 0).
% -----------------------------------------------------------------------------------------------

AvailablePowerFigure = figure('position',[0,50,600,600],'renderer','painters');
tcl = tiledlayout(3,1, 'TileSpacing', 'tight');
tcl.Padding = 'compact';

% y_marker = -1:0.125:1;

% id = find(y_window_x == [0:0.25:1]);

ax1 = nexttile(tcl);
i = find(location == 3);  % X/D = 3: 3D downstream of T1
plot(y_window_h/D, h_abl(i,1).ap, 'sq-', 'MarkerFaceColor', colour.orange, 'MarkerIndices', 1:5:length(y_window_h), 'color', colour.orange,  'DisplayName', '\beta = -10^\circ')
hold on
plot(y_window_h/D, h_abl(i,2).ap, 'sq-', 'MarkerFaceColor', 'k', 'MarkerIndices', 1:5:length(y_window_h),'color', 'k', 'DisplayName', '\beta = 0^\circ')
plot(y_window_h/D, h_abl(i,3).ap, 'sq-', 'MarkerFaceColor', colour.cyan, 'MarkerIndices', 1:5:length(y_window_h), 'color', tud.cyan,  'DisplayName', '\beta = 10^\circ')

L = legend('location', 'northoutside' ,'orientation', 'horizontal', 'NumColumns', 3);
L.AutoUpdate = 'off';

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
% xlabel('y_0/D')
ylabel(sprintf('$X/D$ = %g', location(i)), 'interpreter', 'latex')
xlim([-1, 1])
xticks([-1:0.25:1])
xticklabels("")
ylim([0, 1])
yticks([0:0.25:1])
grid on


ax2 = nexttile(tcl);
i = find(location == 8);  % X/D = 8: 3D downstream of T2
plot(y_window_h/D, h_abl(i,1).ap, 'sq-', 'MarkerFaceColor', colour.orange, 'MarkerIndices', 1:5:length(y_window_h), 'color', colour.orange,  'DisplayName', '\beta = -10^\circ')
hold on
plot(y_window_h/D, h_abl(i,2).ap, 'sq-', 'MarkerFaceColor', 'k', 'MarkerIndices', 1:5:length(y_window_h),'color', 'k', 'DisplayName', '\beta = 0^\circ')
plot(y_window_h/D, h_abl(i,3).ap, 'sq-', 'MarkerFaceColor', colour.cyan, 'MarkerIndices', 1:5:length(y_window_h), 'color', tud.cyan,  'DisplayName', '\beta = 10^\circ')

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
% xlabel('y_0/D')
ylabel(sprintf('$X/D$ = %g', location(i)), 'interpreter', 'latex')
xlim([-1, 1])
xticks([-1:0.25:1])
xticklabels("")
ylim([0, 1])
yticks([0:0.25:1])
grid on


ax3 = nexttile(tcl);
i = find(location == 13);  % X/D = 13: 3D downstream of T3
plot(y_window_h/D, h_abl(i,1).ap, 'sq-', 'MarkerFaceColor', colour.orange, 'MarkerIndices', 1:5:length(y_window_h), 'color', colour.orange,  'DisplayName', '\beta = -10^\circ')
hold on
plot(y_window_h/D, h_abl(i,2).ap, 'sq-', 'MarkerFaceColor', 'k', 'MarkerIndices', 1:5:length(y_window_h),'color', 'k', 'DisplayName', '\beta = 0^\circ')
plot(y_window_h/D, h_abl(i,3).ap, 'sq-', 'MarkerFaceColor', colour.cyan, 'MarkerIndices', 1:5:length(y_window_h), 'color', tud.cyan,  'DisplayName', '\beta = 10^\circ')

xline(0, '--', 'color', colour.grey, 'linewidth', 2, 'handlevisibility', 'off') 
% xlabel('y_0/D')
ylabel(sprintf('$X/D$ = %g', location(i)), 'interpreter', 'latex')
xlim([-1, 1])
xticks([-1:0.25:1])
ylim([0, 1])
yticks([0:0.25:1])
grid on


ylabel(tcl, '$\bar{u}^3/U_{\infty}^3$ [-]', 'interpreter', 'latex', 'fontsize', 13)
xlabel(tcl, '$y_0/D$ [-]', 'interpreter', 'latex', 'fontsize', 13)

set(ax1,'TickLabelInterpreter', 'latex')
set(ax2,'TickLabelInterpreter', 'latex')
set(ax3,'TickLabelInterpreter', 'latex')

exportgraphics(AvailablePowerFigure, sprintf('figures_farm/available_power_lateral.eps'));

%% Plot available power - inline power
% -----------------------------------------------------------------------------------------------
% Not in the paper: C_AP of an in-line HDT (y0 = 0) as a function of X/D for the three pitch cases.
% The planes at the rotor positions X/D = 0, 5, 10 cut through a rotor and are blanked (NaN).
% Grey dashed lines: streamwise rotor extents X/D = +-0.5 about each rotor.
% -----------------------------------------------------------------------------------------------


for i = 1:length(location)
    for j = 1:3
        power = h_abl(i,j).ap;  % C_AP(y0) at plane i, pitch j
        inline_power(i,j) = power(y_window_h == 0);  % C_AP at y0 = 0 (in-line HDT)
        if (i == find(location == 0) || i == find(location == 5) || i == find(location == 10))
            inline_power(i,j) = nan;
        end
    end
end

InlineAvailablePowerFigure = figure('position',[0,50,700,350],'renderer','painters');

plot(location, inline_power(:,1), 'sq-', 'MarkerFaceColor', colour.orange, 'color', colour.orange,  'DisplayName', '\beta = -10^\circ')
hold on
plot(location, inline_power(:,2), 'sq-', 'MarkerFaceColor', 'k', 'color', 'k', 'DisplayName', '\beta = 0^\circ')
plot(location, inline_power(:,3), 'sq-', 'MarkerFaceColor', colour.cyan, 'color', tud.cyan,  'DisplayName', '\beta = 10^\circ')

L = legend('location', 'northoutside' ,'orientation', 'horizontal', 'NumColumns', 3);
L.AutoUpdate = 'off';
xline(-0.5, '--', 'color', colour.grey, 'linewidth', 1, 'handlevisibility', 'off') 
xline(0.5, '--', 'color', colour.grey, 'linewidth', 1, 'handlevisibility', 'off') 
xline(4.5, '--', 'color', colour.grey, 'linewidth', 1, 'handlevisibility', 'off') 
xline(5.5, '--', 'color', colour.grey, 'linewidth', 1, 'handlevisibility', 'off') 
xline(9.5, '--', 'color', colour.grey, 'linewidth', 1, 'handlevisibility', 'off') 
xline(10.5, '--', 'color', colour.grey, 'linewidth', 1, 'handlevisibility', 'off') 
xlim([-1, 15])
xticks([-1:15])
ylim([0, 0.8])
yticks([0:0.2:1])

ylabel('$\bar{u}^3/U_{\infty}^3$ [-]', 'interpreter', 'latex', 'fontsize', 13)
xlabel('$X/D$ [-]', 'interpreter', 'latex', 'fontsize', 13)

exportgraphics(InlineAvailablePowerFigure, sprintf('figures_farm/available_power_inline.eps'));

%% Kinetic energy flux analysis
% ===============================================================================================
% Mean-kinetic-energy (MKE) flux analysis, JRSE 2026 Sec. III D (Eqs. 4-5, Figs. 6-8).
% ===============================================================================================
%% Schematic for the flux surfaces
% -----------------------------------------------------------------------------------------------
% Fig. 6 of JRSE 2026: schematic of the four control surfaces, each spanning X from -1.5D to 15D:
% S1 at Y = -D/2 (leeward rotor edge) and S3 at Y = +D/2 (windward edge), both Z = 30..190 m;
% S2 at Z = 30 m (lower blade tips) and S4 at Z = H + 30 = 190 m (upper tips), both Y = -D/2..D/2.
% Arrows mark the positive (inward) flux direction. Rotors drawn at beta = 0 (j = 2).
% -----------------------------------------------------------------------------------------------
i = 2;  % not used in this section
j = 2;  % pitch index 2 -> beta = 0 deg

SchematicFluxIntegration = figure('position', [100, 100, 750, 300],'renderer','OpenGL');
colormap(brewermap(11,'-RdBu'))
h_rotor = create_HVAWT_3D_new(tower_height, tower_diameter, D, 0, "NACA0021.csv", chord, H, pitch(j));
hold on

%H-Rotor 1st turbine
transpareny = 1;
rotor_colour = 'k';
surf(h_rotor.tower.x/D,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)             
daspect([1 1 1])
surf(h_rotor.strut1.x/D,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut2.x/D,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut3.x/D,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut4.x/D,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut5.x/D,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut6.x/D,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade1.x/D,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade2.x/D,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade3.x/D,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)

%H-Rotor 2nd turbine
surf(h_rotor.tower.x/D + 5,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny) %Tower
surf(h_rotor.strut1.x/D + 5,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut2.x/D + 5,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut3.x/D + 5,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut4.x/D + 5,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut5.x/D + 5,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut6.x/D + 5,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)

surf(h_rotor.blade1.x/D + 5,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade2.x/D + 5,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade3.x/D + 5,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)

%H-Rotor 3rd turbine
surf(h_rotor.tower.x/D + 10,h_rotor.tower.y/D,h_rotor.tower.z/D,'FaceColor',rotor_colour, 'EdgeAlpha',1, FaceAlpha=transpareny)
surf(h_rotor.strut1.x/D + 10,h_rotor.strut1.y/D,h_rotor.strut1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut2.x/D + 10,h_rotor.strut2.y/D,h_rotor.strut2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut3.x/D + 10,h_rotor.strut3.y/D,h_rotor.strut3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut4.x/D + 10,h_rotor.strut4.y/D,h_rotor.strut4.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut5.x/D + 10,h_rotor.strut5.y/D,h_rotor.strut5.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.strut6.x/D + 10,h_rotor.strut6.y/D,h_rotor.strut6.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade1.x/D + 10,h_rotor.blade1.y/D,h_rotor.blade1.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade2.x/D + 10,h_rotor.blade2.y/D,h_rotor.blade2.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)
surf(h_rotor.blade3.x/D + 10,h_rotor.blade3.y/D,h_rotor.blade3.z/D,'FaceColor',rotor_colour, 'LineWidth', 1,'EdgeAlpha',0.9, FaceAlpha=transpareny)

%Define the ground plane
% Assuming the ground spans from x/D = -2 to 15 and y/D = -1.5 to 1.5
x_range = [-5 25];
y_range = [-5 5];
z_level = 0;  % Ground is flat at Z = 0

Ground = D*[x_range(1) x_range(2) x_range(2) x_range(1);  % X coordinates
          y_range(1) y_range(1) y_range(2) y_range(2);  % Y coordinates
          z_level    z_level    z_level    z_level];   % Z coordinates

% Surface
fill3(Ground(1,:)/D, Ground(2,:)/D, Ground(3,:)/D, 'k', ...
    FaceColor=tud.grey, FaceAlpha=0.2, LineStyle='--')

% Corner coordinates [m] of S1-S4 (rows X, Y, Z), X over the full length of the XZ/XY planes.
Surface1 = [
    min(xq_lateral(1,:)), max(xq_lateral(1,:)), max(xq_lateral(1,:)), min(xq_lateral(1,:));
    -D/2, -D/2, -D/2, -D/2;
    30, 30, H+30, H+30];

Surface2 = [
    min(xq_lateral(1,:)), max(xq_lateral(1,:)), max(xq_lateral(1,:)), min(xq_lateral(1,:));
    -D/2, -D/2, D/2, D/2;
    30, 30, 30, 30];

Surface3 = [
    min(xq_lateral(1,:)), max(xq_lateral(1,:)), max(xq_lateral(1,:)), min(xq_lateral(1,:));
    D/2, D/2, D/2, D/2;
    30, 30, H+30, H+30];

Surface4 = [
    min(xq_lateral(1,:)), max(xq_lateral(1,:)), max(xq_lateral(1,:)), min(xq_lateral(1,:));
    -D/2, -D/2, D/2, D/2;
    H+30, H+30, H+30, H+30];

%Surface S1
fill3(Surface1(1,:)/D, Surface1(2,:)/D, Surface1(3,:)/D, 'k', FaceColor=colour.pastel_light_green, FaceAlpha= 0.5, LineWidth=2, EdgeColor=colour.pastel_light_green)

%Surface S2
fill3(Surface2(1,:)/D, Surface2(2,:)/D, Surface2(3,:)/D, 'k', FaceColor=colour.pastel_light_blue, FaceAlpha= 0.3, LineStyle='--', LineWidth=2, EdgeColor=colour.pastel_light_blue)

%Surface S3
fill3(Surface3(1,:)/D, Surface3(2,:)/D, Surface3(3,:)/D, 'k', FaceColor=colour.pastel_light_green, FaceAlpha= 0.3, LineStyle='--', LineWidth=2, EdgeColor=colour.pastel_light_green)

%Surface S4
fill3(Surface4(1,:)/D, Surface4(2,:)/D, Surface4(3,:)/D, 'k', FaceColor=colour.pastel_light_blue, FaceAlpha= 0.5, LineWidth=2, EdgeColor=colour.pastel_light_blue)

% xlabel('X/D [-]')
% ylabel('Y/D [-]')
zlabel('$Z/D$ [-]', 'interpreter', 'latex')
xlabel('$X/D$ [-]', 'interpreter','latex')
ylabel('$Y/D$ [-]', 'interpreter','latex')
xlim([-2, 15])
xticks([-2:2:15])
ylim([-1.5,1.5])
zlim([0,2.5])

v = [12 -10 2];
[caz,cel] = view(v);


%Adding the text of the surfaces
txt1 = '\rightarrow';
txt2 = '\uparrow';
txt3 = '\leftarrow';
txt4 = '\downarrow';
text(15,-1.4, 0.6875, sprintf('$$S_1$$'), ...
    'Interpreter', 'latex', 'fontsize', 13)
text(15,-0.9,0.6875, txt1)

text(15,-0.1,0.5,sprintf('$$S_2$$'), ...
    'Interpreter', 'latex', 'fontsize', 13)
text(15,-0.1,0.15,txt2)

text(15,1, 0.6,sprintf('$$S_3$$'), ...
    'Interpreter', 'latex', 'fontsize', 13)
text(15,0.5, 0.6875,txt3)

text(15,-0.1,1.7,sprintf('$$S_4$$'), ...
    'Interpreter', 'latex', 'fontsize', 13)
text(15,-0.1,1.4,txt4)

grid on
box on
% 
exportgraphics(SchematicFluxIntegration, 'figures_farm/schematic_flux_integration.pdf', 'Resolution', 600);

%% Flux line integration along the surfaces
% -----------------------------------------------------------------------------------------------
% Line-integrated MKE fluxes through S1-S4 at every streamwise station X (input to Figs. 7 and 8).
% On each XZ plane (S1, S3; integration over Z) or XY plane (S2, S4; integration over Y), only the
% part within the rotor extent [min_domain, max_domain]*D is integrated:
%   advective (calculate_flux_kinetic_energy_farm.m):  ke_flux(X) = int (1/2 u^2) v_n ds / (U_inf^3 L_s)
%   turbulent (calculate_flux_Reynolds_stresses_farm.m): re_flux(X) = int u <u'v_n'> ds / (U_inf^3 L_s)
% with v_n = v (S1, S3) or w (S2, S4), <u'v'>, <u'w'> = UPrime2MeanXY / XZ (OpenFOAM fieldAverage of
% the resolved velocity fluctuations), and L_s = D*AR = H (lateral) or D (vertical). These are the
% line-integrated forms of the surface flux Q_S of Eq. (5) for the streamwise MKE 1/2 u^2;
% the raw sign is positive for flow towards +Y / +Z. Results are row vectors over xq(1,:).
% NOTE (helper functions, code unchanged): both helpers set the transverse coordinate to 0 outside
% the integration range (yq = yq.*mask) instead of removing those points, so trapz adds an extra
% trapezoid at each end of the range (coordinate jump between 0 and the first/last in-range point).
% With f the integrand: S1/S3 get about +15 m * f(Z = 30 m) - 95 m * f(Z = 190 m) on top of the
% integral. For S2/S4 the range contains Y = 0, so from the second (i, j) pass on the recomputed mask
% is all-true and f is no longer zeroed outside |Y| <= D/2; the result is then about
% int f dY - 80 m * [f(-D/2) + f(+D/2)] (first pass, S2 at beta = -10: 40 m instead of 80 m).
% ke_flux and re_flux therefore differ from the plain integral over the rotor extent. The published JRSE 2026 Figs. 7-8
% were produced with these helpers as stored (author-confirmed), so this NOTE applies to them.
% Also note that <u'v'>, <u'w'> contain only the resolved (URANS) unsteadiness; the modelled
% Reynolds stress of the k-epsilon closure (-nu_t times the mean strain) is not included.
% -----------------------------------------------------------------------------------------------

%Lateral fluxes H-Rotor (S1, S3)
min_domain = 30/D;  % lower integration bound in Z [D units]: 30 m = lower blade tips
max_domain = 1+30/D;  % upper bound: 190 m = upper blade tips
h_abl_lat = calculate_flux_kinetic_energy_farm(h_abl_lat, xq_lateral, zq_lateral, U, AR, D, max_domain, min_domain, "lateral");  % adds ke_flux(X) (normalised, see above)
h_abl_lat = calculate_flux_Reynolds_stresses_farm(h_abl_lat, xq_lateral, zq_lateral, U, AR, D, max_domain, min_domain, "lateral");  % adds re_flux(X) (normalised, see above)

%Vertical fluxes H-Rotor (S2, S4)
min_domain = -H/2/D;  % integration bounds in Y [D units]: -D/2 (AR = 1)
max_domain = H/2/D;  % +D/2
h_abl_ver = calculate_flux_kinetic_energy_farm(h_abl_ver, xq_vertical, yq_vertical, U, AR, D, max_domain, min_domain,"vertical");  % adds ke_flux(X) for S2 (i = 1) and S4 (i = 2)
h_abl_ver = calculate_flux_Reynolds_stresses_farm(h_abl_ver, xq_vertical, yq_vertical, U, AR, D, max_domain, min_domain,"vertical");  % adds re_flux(X) for S2 and S4

%% Flux of kinetic energy plots
% -----------------------------------------------------------------------------------------------
% Fig. 7 of JRSE 2026: advective MKE flux vs X/D through S1 (top left), S3 (top right), S2 (bottom
% left) and S4 (bottom right), normalised by U_inf^3 D. Fluxes entering the rotor volume are
% positive, so the raw values are negated for S3 (Y = +D/2) and S4 (Z = 190 m). Grey dashed lines:
% upstream/downstream edges X/D = +-0.5 of T1, T2, T3; grey solid line: zero flux.
% -----------------------------------------------------------------------------------------------

FluxLineIntegration = figure('position',[0,50,750,400], 'renderer','painters');
tcl = tiledlayout(2,2,'tilespacing','compact', 'Padding', 'tight');

%Surface 1
i = 1;  % i = 1: plane Y = -D/2 -> S1
ax1 = nexttile(tcl);
plot(xq_lateral(1,:)/D, h_abl_lat(i,1).ke_flux, '-', 'color', colour.orange,  'DisplayName', '$\beta = -10^\circ$', 'LineWidth',1.5)
hold on
plot(xq_lateral(1,:)/D, h_abl_lat(i,2).ke_flux, 'k-',  'DisplayName', '$\beta = 0^\circ$', 'LineWidth',1.5)
plot(xq_lateral(1,:)/D, h_abl_lat(i,3).ke_flux, '-', 'color', tud.cyan,  'DisplayName', '$\beta = 10^\circ$', 'LineWidth',1.5)


Leg = legend('NumColumns', 3, 'interpreter', 'latex', 'fontsize', 12);
Leg.AutoUpdate = 'off';
Leg.Layout.Tile = 'north';

xline(-D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
yline(0, '-', 'color', colour.light_grey, 'linewidth', 0.1, 'handlevisibility', 'off')

xlim([-1.5, 15])
xticks([0:5:15])
xticklabels("")
ylabel('$\frac{1}{2} \int \bar{u}^2\bar{v} dZ$', interpreter='latex', Fontsize=18)
ylim([-0.15, 0.15])
yticks([-0.1:0.1:0.1])
text(12.5,-0.1,sprintf('$$S_1$$'), ...
    'Interpreter', 'latex', 'fontsize', 14);

%Surface 3
i = 2;  % i = 2: plane Y = +D/2 -> S3
ax3 = nexttile(tcl);
% Minus sign: positive v at S3 (Y = +D/2) points out of the rotor volume.
plot(xq_lateral(1,:)/D, -h_abl_lat(i,1).ke_flux, '-', 'color', colour.orange,  'DisplayName', '\beta = -10', 'LineWidth',1.5)
hold on
plot(xq_lateral(1,:)/D, -h_abl_lat(i,2).ke_flux, 'k-',  'DisplayName', '\beta = 0', 'LineWidth',1.5)
plot(xq_lateral(1,:)/D, -h_abl_lat(i,3).ke_flux, '-', 'color', tud.cyan,  'DisplayName', '\beta = 10', 'LineWidth',1.5)


xline(-D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
yline(0, '-', 'color', colour.light_grey, 'linewidth', 0.1, 'handlevisibility', 'off')

% ylabel('$\int \bar{v} K dZ$', interpreter='latex', Fontsize=18)
ylim([-0.15, 0.15])
xlim([-1.5, 15])
yticks([-0.1:0.1:0.1])
xticks([0:5:15])
xticklabels("")
yticklabels("")

text(12.5,-0.1,sprintf('$$S_3$$'), ...
    'Interpreter', 'latex', 'fontsize', 14);


%Surface 2
i = 1;  % i = 1: plane Z = 30 m -> S2
ax2 = nexttile(tcl);
plot(xq_vertical(1,:)/D, h_abl_ver(i,1).ke_flux, '-', 'color', colour.orange,  'DisplayName', '\beta = -10', 'LineWidth',1.5)
hold on
plot(xq_vertical(1,:)/D, h_abl_ver(i,2).ke_flux, 'k-',  'DisplayName', '\beta = 0', 'LineWidth',1.5)
plot(xq_vertical(1,:)/D, h_abl_ver(i,3).ke_flux, '-', 'color', tud.cyan,  'DisplayName', '\beta = 10', 'LineWidth',1.5)

xline(-D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
yline(0, '-', 'color', colour.light_grey, 'linewidth', 0.1, 'handlevisibility', 'off')

ylabel('$\frac{1}{2} \int \bar{u}^2 \bar{w} dY$', interpreter='latex', Fontsize=18)
ylim([-0.15, 0.15])
xlim([-1.5, 15])
yticks([-0.1:0.1:0.1])
xticks([0:5:15])
text(12.5,-0.1,sprintf('$$S_2$$'), ...
    'Interpreter', 'latex', 'fontsize', 14);

%Surface 4
i = 2;  % i = 2: plane Z = 190 m -> S4
ax4 = nexttile(tcl);
% Minus sign: positive w at S4 (Z = 190 m) points out of the rotor volume.
plot(xq_vertical(1,:)/D, -h_abl_ver(i,1).ke_flux, '-', 'color', colour.orange,  'DisplayName', '\beta = -10', 'LineWidth',1.5)
hold on
plot(xq_vertical(1,:)/D, -h_abl_ver(i,2).ke_flux, 'k-',  'DisplayName', '\beta = 0', 'LineWidth',1.5)
plot(xq_vertical(1,:)/D, -h_abl_ver(i,3).ke_flux, '-', 'color', tud.cyan,  'DisplayName', '\beta = 10', 'LineWidth',1.5)

xline(-D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
yline(0, '-', 'color', colour.light_grey, 'linewidth', 0.1, 'handlevisibility', 'off')

% ylabel('$\int \bar{w} K dY$', interpreter='latex', Fontsize=18)
xlabel(tcl, '$X/D$ [-]', interpreter='latex', Fontsize=13)
ylim([-0.15, 0.15])
xlim([-1.5, 15])
yticks([-0.1:0.1:0.1])
xticks([0:5:15])
yticklabels("")
text(12.5,-0.1,sprintf('$$S_4$$'), ...
    'Interpreter', 'latex', 'fontsize', 14);

set(ax1,'TickLabelInterpreter', 'latex', Fontsize=11)
set(ax2,'TickLabelInterpreter', 'latex', Fontsize=11)
set(ax3,'TickLabelInterpreter', 'latex', Fontsize=11)
set(ax4,'TickLabelInterpreter', 'latex', Fontsize=11)


exportgraphics(FluxLineIntegration, 'figures_farm/flux_line_integration.eps');


%% Flux of reynolds stresses
% -----------------------------------------------------------------------------------------------
% Fig. 8 of JRSE 2026: turbulent (Reynolds-stress) MKE flux re_flux vs X/D through S1-S4, same
% layout, sign convention and normalisation as Fig. 7.
% NOTE: the y-axis labels read u<u'w'> dZ for S1/S3 and u<u'v'> dY for S2/S4, whereas the
% computed quantities are u<u'v'> integrated over Z (S1/S3) and u<u'w'> integrated over Y (S2/S4);
% the labels appear swapped.
% -----------------------------------------------------------------------------------------------

ReynoldsLineIntegration = figure('position',[0,50,750,400], 'renderer','painters');
tcl = tiledlayout(2,2,'tilespacing','compact', 'Padding', 'tight');

%Surface 1
i = 1;  % i = 1 -> S1
ax1 = nexttile(tcl);
plot(xq_lateral(1,:)/D, h_abl_lat(i,1).re_flux, '-', 'color', colour.orange,  'DisplayName', '$\beta = -10^\circ$', 'LineWidth',1.5)
hold on
plot(xq_lateral(1,:)/D, h_abl_lat(i,2).re_flux, 'k-',  'DisplayName', '$\beta = 0^\circ$', 'LineWidth',1.5)
plot(xq_lateral(1,:)/D, h_abl_lat(i,3).re_flux, '-', 'color', tud.cyan,  'DisplayName', '$\beta = 10^\circ$', 'LineWidth',1.5)


Leg = legend('NumColumns', 3, 'interpreter', 'latex', 'fontsize', 12);
Leg.AutoUpdate = 'off';
Leg.Layout.Tile = 'north';

xline(-D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
yline(0, '-', 'color', colour.light_grey, 'linewidth', 0.1, 'handlevisibility', 'off')

xlim([-1.5, 15])
xticks([0:5:15])
xticklabels("")
ylabel("$\int \bar{u} \overline{u'w'} dZ$", interpreter='latex', Fontsize=18)
ylim([-0.002, 0.002])
% yticks([-0.15:0.05:0.15])
text(12.5,-0.0015,sprintf('$$S_1$$'), ...
    'Interpreter', 'latex', 'fontsize', 14);

%Surface 3
i = 2;  % i = 2 -> S3
ax3 = nexttile(tcl);
plot(xq_lateral(1,:)/D, -h_abl_lat(i,1).re_flux, '-', 'color', colour.orange,  'DisplayName', '\beta = -10', 'LineWidth',1.5)
hold on
plot(xq_lateral(1,:)/D, -h_abl_lat(i,2).re_flux, 'k-',  'DisplayName', '\beta = 0', 'LineWidth',1.5)
plot(xq_lateral(1,:)/D, -h_abl_lat(i,3).re_flux, '-', 'color', tud.cyan,  'DisplayName', '\beta = 10', 'LineWidth',1.5)


xline(-D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
yline(0, '-', 'color', colour.light_grey, 'linewidth', 0.1, 'handlevisibility', 'off')

% ylabel('$\int \bar{v} K dZ$', interpreter='latex', Fontsize=18)
ylim([-0.002, 0.002])
xlim([-1.5, 15])
% yticks([-0.15:0.05:0.15])
xticks([0:5:15])
xticklabels("")
yticklabels("")

text(12.5,-0.0015,sprintf('$$S_3$$'), ...
    'Interpreter', 'latex', 'fontsize', 14);


%Surface 2
i = 1;  % i = 1 -> S2
ax2 = nexttile(tcl);
plot(xq_vertical(1,:)/D, h_abl_ver(i,1).re_flux, '-', 'color', colour.orange,  'DisplayName', '\beta = -10', 'LineWidth',1.5)
hold on
plot(xq_vertical(1,:)/D, h_abl_ver(i,2).re_flux, 'k-',  'DisplayName', '\beta = 0', 'LineWidth',1.5)
plot(xq_vertical(1,:)/D, h_abl_ver(i,3).re_flux, '-', 'color', tud.cyan,  'DisplayName', '\beta = 10', 'LineWidth',1.5)

xline(-D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
yline(0, '-', 'color', colour.light_grey, 'linewidth', 0.1, 'handlevisibility', 'off')

ylabel("$\int \bar{u} \overline{u'v'} dY$", interpreter='latex', Fontsize=18)
ylim([-0.002, 0.002])
xlim([-1.5, 15])
% yticks([-0.15:0.05:0.15])
xticks([0:5:15])
text(12.5,-0.0015,sprintf('$$S_2$$'), ...
    'Interpreter', 'latex', 'fontsize', 14);

%Surface 4
i = 2;  % i = 2 -> S4
ax4 = nexttile(tcl);
plot(xq_vertical(1,:)/D, -h_abl_ver(i,1).re_flux, '-', 'color', colour.orange,  'DisplayName', '\beta = -10', 'LineWidth',1.5)
hold on
plot(xq_vertical(1,:)/D, -h_abl_ver(i,2).re_flux, 'k-',  'DisplayName', '\beta = 0', 'LineWidth',1.5)
plot(xq_vertical(1,:)/D, -h_abl_ver(i,3).re_flux, '-', 'color', tud.cyan,  'DisplayName', '\beta = 10', 'LineWidth',1.5)

xline(-D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D +5, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(-D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
xline(D/2/D+10, '--', 'color', colour.light_grey, 'linewidth', 0.25, 'handlevisibility', 'off') 
yline(0, '-', 'color', colour.light_grey, 'linewidth', 0.1, 'handlevisibility', 'off')

% ylabel('$\int \bar{w} K dY$', interpreter='latex', Fontsize=18)
xlabel(tcl, '$X/D$ [-]', interpreter='latex', Fontsize=13)
ylim([-0.002, 0.002])
xlim([-1.5, 15])
% yticks([-0.15:0.05:0.15])
xticks([0:5:15])
yticklabels("")
text(12.5,-0.0015,sprintf('$$S_4$$'), ...
    'Interpreter', 'latex', 'fontsize', 14);

set(ax1,'TickLabelInterpreter', 'latex', Fontsize=11)
set(ax2,'TickLabelInterpreter', 'latex', Fontsize=11)
set(ax3,'TickLabelInterpreter', 'latex', Fontsize=11)
set(ax4,'TickLabelInterpreter', 'latex', Fontsize=11)

exportgraphics(ReynoldsLineIntegration, 'figures_farm/Reynolds_line_integration.eps');