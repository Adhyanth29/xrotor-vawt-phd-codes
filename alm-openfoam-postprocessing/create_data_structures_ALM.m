% create_data_structures_ALM.m
% Early (small-scale) X-Rotor vs H-Rotor ALM comparison: reads the cross-stream wake planes of a D = 0.3 m
% X-Rotor and an H-Rotor ('Ming_rotor') with case tag Re2e4, U_inf = 5 m/s, beta = -10, 0, +10 deg, interpolates
% them on a regular grid and saves struct arrays for plotting_ALM_scaled.m. Predecessor of the full-scale
% comparison in create_data_structures_XvH_full.m (Phys. Fluids 2024).
% Not linked to a publication (exploratory small-scale study).
%
% Expected inputs (relative to the working folder):
%   X_rotor_small/Xrotor_P<beta>/xrotor_Re2e4_xd_<n>.csv  X-Rotor YZ plane at X/D = n, n = 1, 3, 5, 7
%   Ming_rotor/P<beta>/hvawt_Re2e4_xd_<n>.csv             H-Rotor YZ plane at X/D = n
%   P<beta> = blade pitch offset [deg]; Re2e4 = Reynolds-number tag of the case (reference length and velocity
%   not stated in the script).
% Outputs: data_structures/{x, h, yq, zq, y_quiver, z_quiver}.mat and colour.mat. NOTE: same file names as
% create_data_XROTOR_full.m (x.mat, yq.mat, ...), so whichever script runs last wins.
%
% Struct x(i,j) / h(i,j): i = plane (X/D = loc(i)), j = pitch case (beta = pitch(j)).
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
% Depends on: ReadALM_X.m, ReadALM_H.m.
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the ALM + OpenFOAM data from all the data planes of the X vs H comparison
clear all

%% Variables
D = 0.3;  % rotor diameter [m] (small-scale rotors)
U = 5;  % freestream velocity [m/s] (not used further)
timestep_mask = 3;   %This is to filter out the initial timesteps before the flow has reached steady state
%%
% To read the X data
loc = 1:2:7;  % plane numbers in the CSV names: X/D = 1, 3, 5, 7
pitch = -10:10:10;  % blade pitch offsets beta [deg]
% Loop over planes (i) and pitch cases (j); both rotors share the same D here.
for i = 1:4
    for j = 1:3
        filename = sprintf('X_rotor_small/Xrotor_P%g/xrotor_Re2e4_xd_%g.csv',pitch(j),loc(i));
        % NOTE: the current ReadALM_X.m returns 10 outputs [U,V,W,epsilon,k,nut,p,X,Y,Z]; this call requests 9
        % (no nut). With the current reader, nut would be stored in .p, p in .X, X in .Y and Y in .Z. The script
        % was presumably run with an earlier 9-output version of the reader; check the signature before re-running.
        % The same applies to the ReadALM_H call below.
        [x(i,j).U, x(i,j).V, x(i,j).W, x(i,j).epsilon, x(i,j).k, x(i,j).p, x(i,j).X, x(i,j).Y, x(i,j).Z] = ReadALM_X(filename, D, timestep_mask);

        filename = sprintf('Ming_rotor/P%g/hvawt_Re2e4_xd_%g.csv',pitch(j),loc(i));
        [h(i,j).U, h(i,j).V, h(i,j).W, h(i,j).epsilon, h(i,j).k, h(i,j).p, h(i,j).X, h(i,j).Y, h(i,j).Z] = ReadALM_H(filename, D, timestep_mask);
    end
end

%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) on the scattered CSV points.
for i = 1:4
    for j = 1:3

        %Intepolating data of XRotor to be used in custom mesh grid.
        x(i,j).F_u = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).U);
        x(i,j).F_v = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).V);
        x(i,j).F_w = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).W);
%         x(i,j).F_vort = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).vorticity);

        %Intepolating data of HRotor to be used in custom mesh grid.
        h(i,j).F_u = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).U);
        h(i,j).F_v = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).V);
        h(i,j).F_w = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).W);
%         h(i,j).F_vort = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).vorticity);
    end 
end

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - common for both rotors
yq = -1.5*D:0.001:1.5*D;  % lateral grid -1.5D..1.5D, absolute step 1 mm [m]
zq = -1.5*D:0.001:1.5*D;  % vertical grid, same range and step [m]
[yq, zq] = meshgrid(yq, zq);

%Mesh grid for quiver plots overlay - common for both rotors
y_quiver = -1.5*D: 0.025: 1.5*D;  % coarse 25 mm grid for quiver arrows [m]
z_quiver = -1.5*D: 0.025: 1.5*D;
[y_quiver, z_quiver] = meshgrid(y_quiver, z_quiver);

for i = 1:4
    for j = 1:3

        %Creating new velocities based on mesh grid
        x(i,j).uq = x(i,j).F_u(yq, zq);
        x(i,j).vq = x(i,j).F_v(yq, zq);
        x(i,j).wq = x(i,j).F_w(yq, zq);
        [x(i,j).vortq, ] = curl(yq, zq, x(i,j).vq, x(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]

        h(i,j).uq = h(i,j).F_u(yq, zq);
        h(i,j).vq = h(i,j).F_v(yq, zq);
        h(i,j).wq = h(i,j).F_w(yq, zq);
        [h(i,j).vortq, ] = curl(yq, zq, h(i,j).vq, h(i,j).wq);
        

        %Creating v and w values for both rotors with interpolant
        x(i,j).v_quiver = x(i,j).F_v(y_quiver, z_quiver);
        x(i,j).w_quiver = x(i,j).F_w(y_quiver, z_quiver);
        
        h(i,j).v_quiver = h(i,j).F_v(y_quiver, z_quiver);
        h(i,j).w_quiver = h(i,j).F_w(y_quiver, z_quiver);
        
    end
end


% NOTE: overwrites the data_structures/ files of create_data_XROTOR_full.m.
%% Save the data as structures
save('data_structures/x.mat', 'x');
save('data_structures/h.mat', 'h');
save('data_structures/yq.mat', 'yq');
save('data_structures/zq.mat', 'zq');
save('data_structures/y_quiver.mat', 'y_quiver');
save('data_structures/z_quiver.mat', 'z_quiver');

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

