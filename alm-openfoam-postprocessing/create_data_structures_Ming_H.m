% create_data_structures_Ming_H.m
% Reads the ALM wake planes of 'Ming's' H-Rotor: D = 160 m and A = D^2 (AR = 1) as set below, i.e. presumably the
% 3-bladed 8 MW H-Rotor design of Huang (the
% turbine later used in the JRSE 2026 wind-farm paper), case L005_NDS (per the original header: no dynamic stall,
% with flow curvature; 'L005' not explained here). U_inf = 10 m/s, beta = 0. Interpolates the planes onto a regular
% grid and saves them for plotting_ALM_Ming_full_H.m (presumably a test of the H-Rotor set-up before the farm runs).
% Not linked to a publication (exploratory / internal analysis); possibly related to the JRSE 2026 set-up, not confirmed.
%
% Expected inputs (hard-coded absolute path on drive O:):
%   O:/ALM-OpenFOAM/Adhyanth_cases/Ming_rotor/L005_NDS/hvawt_Re5e6_xL_<n>.csv  YZ plane at X/L = n, n = 0..10
%   (L = sqrt(A) = D here because AR = 1; Re5e6 = Reynolds-number tag of the case, definition not stated in the
%   script; the JRSE 2026 farm cases use polars at Re = 1.5e7).
% Outputs: data_structures_test/{h_ming, yq_h_ming, zq_h_ming, y_quiver_h_ming, z_quiver_h_ming}.mat and colour.mat.
%
% Struct h_ming(i,1): i = plane (X/L = loc(i)); second index is a single case (beta = 0).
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
% Depends on: ReadALM_H.m.
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read Ming's L005 simulation with no dynamic stall - with flow curvature
clear all

%% Variables
D_hrotor = 160;  % H-Rotor diameter [m] (Huang's 8 MW design)
A = D_hrotor^2;  % frontal area A = H*D with H = D (AR = 1) [m^2]
L = sqrt(A);  % L = sqrt(A) = D = 160 m
U = 10;  % freestream velocity [m/s] (not used further)
%This is to filter out the initial timesteps before the flow has reached steady state
timestep_mask_h = 6;
Re = 5e6;  % Reynolds-number tag of the case files (not used further)
%%
% To read the X data
loc = 0:10;  % plane numbers in the CSV names: X/L = 0..10
pitch = 0;  % single pitch case beta = 0 deg (not used in the loop)
% Loop over planes (i); j = 1 is the only case.
for i = 1:length(loc)
    for j = 1
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/Ming_rotor/L005_NDS/hvawt_Re5e6_xL_%g.csv',loc(i));
        % NOTE: the current ReadALM_H.m returns 10 outputs [U,V,W,epsilon,k,nut,p,X,Y,Z]; this call requests 9
        % (no nut). With the current reader, nut would be stored in .p, p in .X, X in .Y and Y in .Z. The script
        % was presumably run with an earlier 9-output version of the reader; check the signature before re-running.
        [h_ming(i,j).U, h_ming(i,j).V, h_ming(i,j).W, h_ming(i,j).epsilon, h_ming(i,j).k, h_ming(i,j).p, h_ming(i,j).X, h_ming(i,j).Y, h_ming(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);
    end
end

%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) on the scattered CSV points.
for i = 1:length(loc)
    for j = 1
        %Intepolating data of HRotor to be used in custom mesh grid.
        h_ming(i,j).F_u = scatteredInterpolant(h_ming(i,j).Y, h_ming(i,j).Z, h_ming(i,j).U);
        h_ming(i,j).F_v = scatteredInterpolant(h_ming(i,j).Y, h_ming(i,j).Z, h_ming(i,j).V);
        h_ming(i,j).F_w = scatteredInterpolant(h_ming(i,j).Y, h_ming(i,j).Z, h_ming(i,j).W);
%         h(i,j).F_vort = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).vorticity);
    end 
end

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - H-Rotor
yq_h_ming = -1.5*D_hrotor:0.005*D_hrotor:1.5*D_hrotor;  % lateral grid -1.5D..1.5D in steps of 0.005D [m]
zq_h_ming = -1.5*D_hrotor:0.005*D_hrotor:1.5*D_hrotor;  % vertical grid, same range and spacing [m] (Z = 0 at mid-height)
[yq_h_ming, zq_h_ming] = meshgrid(yq_h_ming, zq_h_ming);

%Mesh grid for quiver plots overlay - H-Rotor
y_quiver_h_ming = -1.5*D_hrotor: 0.125*D_hrotor: 1.5*D_hrotor;  % coarse 0.125D grid for quiver arrows [m]
z_quiver_h_ming = -1.5*D_hrotor: 0.125*D_hrotor: 1.5*D_hrotor;
[y_quiver_h_ming, z_quiver_h_ming] = meshgrid(y_quiver_h_ming, z_quiver_h_ming);

for i = 1:length(loc)
    for j = 1

        %Creating new velocities based on mesh grid
        h_ming(i,j).uq = h_ming(i,j).F_u(yq_h_ming, zq_h_ming);
        h_ming(i,j).vq = h_ming(i,j).F_v(yq_h_ming, zq_h_ming);
        h_ming(i,j).wq = h_ming(i,j).F_w(yq_h_ming, zq_h_ming);
        [h_ming(i,j).vortq, ] = curl(yq_h_ming, zq_h_ming, h_ming(i,j).vq, h_ming(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]
        

        %Creating v and w values for both rotors with interpolant      
        h_ming(i,j).v_quiver = h_ming(i,j).F_v(y_quiver_h_ming, z_quiver_h_ming);
        h_ming(i,j).w_quiver = h_ming(i,j).F_w(y_quiver_h_ming, z_quiver_h_ming);
        
    end
end


% Outputs (folder data_structures_test/ must exist).
%% Save the data as structures
save('data_structures_test/h_ming.mat', 'h_ming');
save('data_structures_test/yq_h_ming.mat', 'yq_h_ming');
save('data_structures_test/zq_h_ming.mat', 'zq_h_ming');
save('data_structures_test/y_quiver_h_ming.mat', 'y_quiver_h_ming');
save('data_structures_test/z_quiver_h_ming.mat', 'z_quiver_h_ming');
% save('data_structures_full/h_no_strut.mat', 'h_no_strut');
% save('data_structures_test/x_lower_pitch.mat', 'x_lower_pitch');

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

