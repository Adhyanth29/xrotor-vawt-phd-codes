% create_data_structure_X_rotor_lab_scale_no_ds.m
% Reads the wake planes of the lab-scale X-Rotor ALM baseline case without dynamic stall (folder
% XRotor_pitch0_eps2: beta = 0, eps/Delta_grid = 2), interpolates them on a regular grid and saves them as
% x_eps2_no_ds for plot_ALM_lab_scale_X_rotor.m (comparison with the dynamic-stall cases). (The original first-line
% title is copied from the eps-variation script.)
% Lab-scale X-Rotor ALM case: D = 0.6 m (the 0.6 m lab-scale X-Rotor ALM validation study, thesis / paper in
% preparation), U_inf = 2.7 m/s. 'Re8e4' / Re = 8e4 is the Reynolds-number tag of the CSV names (cf. the polar
% name NACA0021_Re8e4_xfoil_ncrit8 in plot_ALM_lab_scale_rotor_performance.m); it is not the operating chord
% Reynolds number: with c = 0.03 m and lambda = 5.55 set in that script, lambda*U*c/nu is about 3e4.
% Folder-name codes: eps<e> = ALM kernel width eps/Delta_grid;
% DS / NDS = dynamic-stall model on / off; FC / NFC = flow-curvature correction on / off (meanings confirmed by the
% code comments in create_data_structure_X_rotor_lab_scale_eps_variation.m); xD_<n> = YZ plane at X/D = n, n = 0..10.
% Not linked to a publication (unpublished 0.6 m lab-scale ALM study; possibly related to the PhD thesis, not confirmed).
%
% Expected inputs (hard-coded absolute path on drive O:):
%   O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps2/xrotor_Re8e4_xD_<n>.csv
% Outputs: data_structures_lab_scale_test/{x_eps2_no_ds, yq_x, zq_x, y_quiver_x, z_quiver_x}.mat and colour.mat.
%
% Struct x_eps2_no_ds(i,1): i = plane (X/D = loc(i)); single case (pitch list is not used).
% Fields filled from the reader (values at the scattered CSV sample points, column vectors):
%   U, V, W   time-averaged velocity components [m/s]; X streamwise, Y lateral, Z vertical (in the published
%             cases Y>0 is the windward and Y<0 the leeward side; rotation sense not checked for this case)
%   epsilon   time-averaged turbulence dissipation rate of the k-epsilon closure [m^2/s^3] (NOT the ALM kernel width)
%   k         modelled turbulence kinetic energy [m^2/s^2]
%   nut       eddy viscosity nu_t [m^2/s] (only where the call requests it, see NOTE on the reader signature)
%   p         pressure as written by pimpleFoam, i.e. kinematic pressure p/rho [m^2/s^2]
%   X, Y, Z   sample-point coordinates [m] (dimensional, rotor-centred as set up in the case)
% Fields added here:
%   F_*       scatteredInterpolant objects (linear; default linear extrapolation outside the sampled points)
%   uq,vq,wq  velocities resampled on the regular grid [m/s] (other '*q' fields likewise for k, epsilon, nut, p)
%   vortq     streamwise vorticity omega_x = dW/dY - dV/dZ [1/s] from MATLAB curl on the regular (Y,Z) grid
%   v_quiver, w_quiver  in-plane velocities on the coarse quiver grid [m/s] (arrow overlays)
% Time averaging is done inside the reader: only snapshots with export time-step index > timestep_mask are used,
% consecutive snapshots are averaged pairwise and weighted by their time interval (start-up transient discarded).
% Points outside |Y| < 1.5D and |Z| < 1.5D (ABL readers: 0 < Z < 2.5D) are dropped by the reader.
% Depends on: ReadALM_X.m (10-output version, including nut).
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the mesh control attempts with various epsilon/delta_x
clear all

%% Variables
D = 0.6;  % rotor diameter at the blade tips [m] (lab-scale X-Rotor)
% A = 12870;
% L = sqrt(A);
U = 2.7;  % freestream velocity [m/s] (not used further)
%This is to filter out the initial timesteps before the flow has reached steady state
timestep_mask_x = 5;  % readers average only snapshots with time-step index > 5
Re = 8e4;  % Reynolds-number tag of the case files / polars (not used further; see header)
%%
% To read the X data
loc = 0:10;  % plane numbers in the CSV names: X/D = 0..10
pitch = -10:10:10;  % not used: only pitch 0 is read
% Loop over planes (i); j = 1 is the only case.
for i = 1:length(loc)
    for j = 1

        % NOTE: the comment below is copied from the DS script; this folder is the no-dynamic-stall baseline.
        %Dynamic stall only - lower Re
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps2/xrotor_Re8e4_xD_%g.csv',loc(i));
        [x_eps2_no_ds(i,j).U, x_eps2_no_ds(i,j).V, x_eps2_no_ds(i,j).W, ...
         x_eps2_no_ds(i,j).epsilon, x_eps2_no_ds(i,j).k, x_eps2_no_ds(i,j).nut, x_eps2_no_ds(i,j).p, ...
         x_eps2_no_ds(i,j).X, x_eps2_no_ds(i,j).Y, x_eps2_no_ds(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);

    end
end

%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) on the scattered CSV points (also for k, nut, epsilon).
for i = 1:length(loc)
    for j = 1

        %Intepolating data of HRotor to be used in custom mesh grid.
        x_eps2_no_ds(i,j).F_u = scatteredInterpolant(x_eps2_no_ds(i,j).Y, x_eps2_no_ds(i,j).Z, x_eps2_no_ds(i,j).U);
        x_eps2_no_ds(i,j).F_v = scatteredInterpolant(x_eps2_no_ds(i,j).Y, x_eps2_no_ds(i,j).Z, x_eps2_no_ds(i,j).V);
        x_eps2_no_ds(i,j).F_w = scatteredInterpolant(x_eps2_no_ds(i,j).Y, x_eps2_no_ds(i,j).Z, x_eps2_no_ds(i,j).W);
        x_eps2_no_ds(i,j).F_k = scatteredInterpolant(x_eps2_no_ds(i,j).Y, x_eps2_no_ds(i,j).Z, x_eps2_no_ds(i,j).k);
        x_eps2_no_ds(i,j).F_nut = scatteredInterpolant(x_eps2_no_ds(i,j).Y, x_eps2_no_ds(i,j).Z, x_eps2_no_ds(i,j).nut);
        x_eps2_no_ds(i,j).F_epsilon = scatteredInterpolant(x_eps2_no_ds(i,j).Y, x_eps2_no_ds(i,j).Z, x_eps2_no_ds(i,j).epsilon);

    end 
end

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - H-Rotor
yq_x = -1.5*D:0.005*D:1.5*D;  % lateral grid -1.5D..1.5D in steps of 0.005D [m]
zq_x = -1.5*D:0.005*D:1.5*D;  % vertical grid, same range and spacing [m]
[yq_x, zq_x] = meshgrid(yq_x, zq_x);

%Mesh grid for quiver plots overlay - H-Rotor
y_quiver_x = -1.5*D: 0.125*D: 1.5*D;  % coarse 0.125D grid for quiver arrows [m]
z_quiver_x = -1.5*D: 0.125*D: 1.5*D;
[y_quiver_x, z_quiver_x] = meshgrid(y_quiver_x, z_quiver_x);

for i = 1:length(loc)
    for j = 1
        %Creating new velocities based on mesh grid
        x_eps2_no_ds(i,j).uq = x_eps2_no_ds(i,j).F_u(yq_x, zq_x);
        x_eps2_no_ds(i,j).vq = x_eps2_no_ds(i,j).F_v(yq_x, zq_x);
        x_eps2_no_ds(i,j).wq = x_eps2_no_ds(i,j).F_w(yq_x, zq_x);
        [x_eps2_no_ds(i,j).vortq, ] = curl(yq_x, zq_x, x_eps2_no_ds(i,j).vq, x_eps2_no_ds(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]

        %Creating v and w values for both rotors with interpolant      
        x_eps2_no_ds(i,j).v_quiver = x_eps2_no_ds(i,j).F_v(y_quiver_x, z_quiver_x);
        x_eps2_no_ds(i,j).w_quiver = x_eps2_no_ds(i,j).F_w(y_quiver_x, z_quiver_x);

        x_eps2_no_ds(i,j).kq = x_eps2_no_ds(i,j).F_k(yq_x, zq_x);
        x_eps2_no_ds(i,j).nutq = x_eps2_no_ds(i,j).F_nut(yq_x, zq_x);
        x_eps2_no_ds(i,j).epsilonq = x_eps2_no_ds(i,j).F_epsilon(yq_x, zq_x);
    end
end


% Outputs (folder data_structures_lab_scale_test/ must exist).
%% Save the data as structures
save('data_structures_lab_scale_test/x_eps2_no_ds.mat', 'x_eps2_no_ds');
save('data_structures_lab_scale_test/yq_x.mat', 'yq_x');
save('data_structures_lab_scale_test/zq_x.mat', 'zq_x');
save('data_structures_lab_scale_test/y_quiver_x.mat', 'y_quiver_x');
save('data_structures_lab_scale_test/z_quiver_x.mat', 'z_quiver_x');

% Colour palette (hex strings or RGB triplets) shared by the plotting scripts; saved to colour.mat in the
% working folder (overwritten by every create_* script).
%% Create colour scheme
colour.grey = [0.35, 0.35, 0.35];
colour.cyan = '#00A6D6';
colour.dark_blue = '#0066a2';
colour.light_blue = '#82d7c6';
colour.green = '#00a390';
colour.light_green = '#99d28c';
colour.red = '#c3312f';
colour.orange = '#fd8d3c';
colour.light_orange = '#fdd0a2';
colour.yellow = '#f1be3e';
colour.sea_blue = '#f2fbff';
colour.tiffany_blue = '#00ADBE';
colour.sapphire = '#0F6988';
colour.cetacean = '#031944';
colour.pastel_green = '#33a02c';
colour.pastel_blue = '#2171b5';
colour.pastel_light_blue = '#9ecae1';
colour.pastel_light_green = '#b2df8a';
colour.pastel_dark_blue = '#08306b';
colour.purple = '#8da0cb';
save('colour.mat', 'colour');