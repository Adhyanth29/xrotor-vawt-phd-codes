% create_data_XROTOR_full_lower_pitched.m
% Builds cross-stream wake-plane data for full-scale X-Rotor ALM cases in which the lower blades are pitched
% together with the upper blades (folder 'Xrotor_P<beta>_lower_P<beta>': upper and lower pitch both = beta).
% Planes are at X/L = 0..10 with L = sqrt(A) = 113.4 m (momentum length scale of Phys. Fluids 2024). Not linked to a publication (exploratory / internal analysis); possibly an earlier
% processing step of the Phys. Fluids 2024 X vs H study, not confirmed - the final published cases are read by
% create_data_structures_XvH_full.m.
%
% Expected inputs (hard-coded absolute path on drive O:):
%   O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/Xrotor_P<beta>_lower_P<beta>/xrotor_Re1.5e7_xL_<n>.csv, n = 0..10
%   ('xL_n' = YZ plane at X/L = n; Re1.5e7 = chord Reynolds number of the polars).
% Outputs: data_structures_lower/{x_lower, yq, zq, y_quiver, z_quiver}.mat, colour.mat and tud.mat (TU Delft
% house colours). NOTE: plotting_ALM_full_lower_pitched.m uses x_lower but does not load it from this folder.
%
% Struct x_lower(i,j): i = plane index (X/L = i-1), j = pitch case (beta = pitch(j)).
% Fields filled from the reader (values at the scattered CSV sample points, column vectors):
%   U, V, W   time-averaged velocity components [m/s]; X streamwise, Y lateral (Y>0 windward, Y<0 leeward), Z vertical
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
% Depends on: ReadALM_X.m.
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the ALM + OpenFOAM data for the full-scale turbines - WindTech2023 Conference plots
clear all

%% Variables
D = 150;  % rotor diameter at the blade tips [m]
A = 12870;  % frontal area A of the X-Rotor [m^2]
L = sqrt(A);  % characteristic length L = sqrt(A) = 113.4 m used to place the planes (X/L)
U = 12;  % freestream velocity U_inf [m/s] (not used further)
timestep_mask = 6;  % readers average only snapshots with time-step index > 6
%%
% To read the X data
% NOTE: the file names use xL_<n> (X/L = n, L = sqrt(A)); the original comment below says X/D.
loc = 1:1:11;  %Planes start from X/D = 0 to X/D = 10
pitch = -10:10:10;  % blade pitch offsets beta [deg]
% Loop over planes (i, X/L = loc(i)-1) and pitch cases (j).
for i = 1:11
    for j = 1:3
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/Xrotor_P%g_lower_P%g/xrotor_Re1.5e7_xL_%g.csv',pitch(j),pitch(j),loc(i)-1);
        % NOTE: the current ReadALM_X.m returns 10 outputs [U,V,W,epsilon,k,nut,p,X,Y,Z]; this call requests 9
        % (no nut). With the current reader, nut would be stored in .p, p in .X, X in .Y and Y in .Z. The script
        % was presumably run with an earlier 9-output version of the reader; check the signature before re-running.
        [x_lower(i,j).U, x_lower(i,j).V, x_lower(i,j).W, x_lower(i,j).epsilon, x_lower(i,j).k, x_lower(i,j).p, x_lower(i,j).X, x_lower(i,j).Y, x_lower(i,j).Z] = ReadALM_X(filename, D, timestep_mask);
    end
end


%% Creating interpolant and storing with data structure

for i = 1:11
    for j = 1:3
        %Intepolating data of XRotor to be used in custom mesh grid.
        x_lower(i,j).F_u = scatteredInterpolant(x_lower(i,j).Y, x_lower(i,j).Z, x_lower(i,j).U);
        x_lower(i,j).F_v = scatteredInterpolant(x_lower(i,j).Y, x_lower(i,j).Z, x_lower(i,j).V);
        x_lower(i,j).F_w = scatteredInterpolant(x_lower(i,j).Y, x_lower(i,j).Z, x_lower(i,j).W);
    end
end


%         %Intepolating data of XRotor XY plane to be used in custom mesh grid.
%         x_vertical.F_u = scatteredInterpolant(x_vertical.X, x_vertical.Y, x_vertical.U);
%         x_vertical.F_v = scatteredInterpolant(x_vertical.X, x_vertical.Y, x_vertical.V);
%         x_vertical.F_w = scatteredInterpolant(x_vertical.X, x_vertical.Y, x_vertical.W);

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - common for both rotors
yq = -1.5*D:0.005*D:1.5*D;  % lateral grid -1.5D..1.5D in steps of 0.005D (601 points) [m]
zq = -1.5*D:0.005*D:1.5*D;  % vertical grid, same range and spacing [m] (Z = 0 at the cross-beam)
[yq, zq] = meshgrid(yq, zq);

%Mesh grid for quiver plots overlay - common for both rotors
y_quiver = -1.5*D: 0.125*D: 1.5*D;  % coarse 0.125D grid for quiver arrows [m]
z_quiver = -1.5*D: 0.125*D: 1.5*D;
[y_quiver, z_quiver] = meshgrid(y_quiver, z_quiver);

for i = 1:11
    for j = 1:3
        %Creating new velocities based on mesh grid
        x_lower(i,j).uq = x_lower(i,j).F_u(yq, zq);
        x_lower(i,j).vq = x_lower(i,j).F_v(yq, zq);
        x_lower(i,j).wq = x_lower(i,j).F_w(yq, zq);
        [x_lower(i,j).vortq, ] = curl(yq, zq, x_lower(i,j).vq, x_lower(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]
        

        %Creating v and w values for both rotors with interpolant
        x_lower(i,j).v_quiver = x_lower(i,j).F_v(y_quiver, z_quiver);
        x_lower(i,j).w_quiver = x_lower(i,j).F_w(y_quiver, z_quiver);
    end
end


% Outputs (folder data_structures_lower/ must exist).
%% Save the data as structures
save('data_structures_lower/x_lower.mat', 'x_lower');
save('data_structures_lower/yq.mat', 'yq');
save('data_structures_lower/zq.mat', 'zq');
save('data_structures_lower/y_quiver.mat', 'y_quiver');
save('data_structures_lower/z_quiver.mat', 'z_quiver');


% Colour palette (hex strings or RGB triplets) shared by the plotting scripts; saved to colour.mat in the
% working folder (overwritten by every create_* script).
%% Create colour scheme
colour.grey = [0.65, 0.65, 0.65];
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
colour.transparent = [0, 0, 0, 0];
save('colour.mat', 'colour');

% TU Delft corporate colours, saved to tud.mat (loaded by several plotting scripts).
%% TUD colour scheme
tud.grey = [0.25, 0.25, 0.25];
tud.cyan = '#00A6D6';
tud.white = '#FFFFFF';
tud.black = '#000000';
tud.dark_blue = '#0c2340';
tud.turquoise = '#00B8C8';
tud.blue = '#0076c2';
tud.purple = '#6f1d77';
tud.pink = '#ef60a3';
tud.raspberry = '#a50034';
tud.red = '#e03c31';
tud.orange = '#ec6842';
tud.yellow = '#ffb81c';
tud.light_green = '#6cc24a';
tud.dark_green = '#009b77';
save('tud.mat', 'tud');
