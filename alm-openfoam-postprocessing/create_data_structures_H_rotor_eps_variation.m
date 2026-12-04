% create_data_structures_H_rotor_eps_variation.m
% Sensitivity of the H-Rotor wake to the ALM Gaussian kernel width eps/Delta_grid. Companion to Phys. Fluids 2024,
% Appendix A, where eps/Delta_grid is tuned on the BLADE LOADS (Fig. 13); the wake planes processed here are not
% shown in the paper. (eps = width of the Gaussian force-projection kernel, Delta_grid = cell size.)
% Reads the wake planes of the full-scale H-Rotor (D = 122.55 m, U_inf = 12 m/s, beta = 0)
% for eps/Delta_grid = 2, 2.5, 3 and 4 from mesh-control attempt 7, interpolates them on a regular grid and saves
% them for plot_ALM_variation_epsilon_delta_x.m.
%
% Expected inputs (hard-coded absolute path on drive O:):
%   O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P0_full_mesh_control_attempt7_eps<e>/hvawt_Re1.5e7_xL_<n>.csv
%   eps<e> = eps/Delta_grid (2, 2p5 = 2.5, 3, 4); P0 = zero pitch; xL_<n> = YZ plane at X/L = n, n = 0..10,
%   L = sqrt(A) = 113.4 m. The grid of 'attempt7' is likely D/40 (author's recollection; not stated in this script).
% Outputs: data_structures_test/{h_eps2, h_eps2p5, h_eps3, h_eps4, yq_h, zq_h, y_quiver_h, z_quiver_h}.mat and
% colour.mat.
%
% Struct h_eps<e>(i,1): i = plane (X/L = loc(i)); one case per struct (kernel width in the variable name).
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
% Depends on: ReadALM_H.m.
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the mesh control attempts with various epsilon/delta_x
clear all

%% Variables
D_hrotor = 122.55;  % H-Rotor diameter [m] (scaled to the X-Rotor, Phys. Fluids 2024 Table I)
A = 12870;  % frontal area A [m^2]
L = sqrt(A);  % L = sqrt(A) = 113.4 m (planes at X/L)
U = 12;  % freestream velocity [m/s] (not used further)
%This is to filter out the initial timesteps before the flow has reached steady state
timestep_mask_h = 1;  % readers average only snapshots with time-step index > 1
Re = 1.5e7;  % chord Reynolds number of the polars, 1.5e7 (not used further)
%%
% To read the X data
loc = 0:10;  % plane numbers in the CSV names: X/L = 0..10
pitch = 0;  % single pitch case beta = 0 deg (not used in the loop)
% Loop over planes (i); one struct per eps/Delta_grid value.
for i = 1:length(loc)
    for j = 1
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P0_full_mesh_control_attempt7_eps2/hvawt_Re1.5e7_xL_%g.csv',loc(i));
        % NOTE: the current ReadALM_H.m returns 10 outputs [U,V,W,epsilon,k,nut,p,X,Y,Z]; this call requests 9
        % (no nut). With the current reader, nut would be stored in .p, p in .X, X in .Y and Y in .Z. The script
        % was presumably run with an earlier 9-output version of the reader; check the signature before re-running.
        [h_eps2(i,j).U, h_eps2(i,j).V, h_eps2(i,j).W, h_eps2(i,j).epsilon, h_eps2(i,j).k, h_eps2(i,j).p, h_eps2(i,j).X, h_eps2(i,j).Y, h_eps2(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);

        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P0_full_mesh_control_attempt7_eps2p5/hvawt_Re1.5e7_xL_%g.csv',loc(i));
        [h_eps2p5(i,j).U, h_eps2p5(i,j).V, h_eps2p5(i,j).W, h_eps2p5(i,j).epsilon, h_eps2p5(i,j).k, h_eps2p5(i,j).p, h_eps2p5(i,j).X, h_eps2p5(i,j).Y, h_eps2p5(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);

        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P0_full_mesh_control_attempt7_eps3/hvawt_Re1.5e7_xL_%g.csv',loc(i));
        [h_eps3(i,j).U, h_eps3(i,j).V, h_eps3(i,j).W, h_eps3(i,j).epsilon, h_eps3(i,j).k, h_eps3(i,j).p, h_eps3(i,j).X, h_eps3(i,j).Y, h_eps3(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);

        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P0_full_mesh_control_attempt7_eps4/hvawt_Re1.5e7_xL_%g.csv',loc(i));
        [h_eps4(i,j).U, h_eps4(i,j).V, h_eps4(i,j).W, h_eps4(i,j).epsilon, h_eps4(i,j).k, h_eps4(i,j).p, h_eps4(i,j).X, h_eps4(i,j).Y, h_eps4(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);

        % NOTE: repeats the eps/Delta_grid = 2.5 read of the lines above (same file, same result).
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P0_full_mesh_control_attempt7_eps2p5/hvawt_Re1.5e7_xL_%g.csv',loc(i));
        [h_eps2p5(i,j).U, h_eps2p5(i,j).V, h_eps2p5(i,j).W, h_eps2p5(i,j).epsilon, h_eps2p5(i,j).k, h_eps2p5(i,j).p, h_eps2p5(i,j).X, h_eps2p5(i,j).Y, h_eps2p5(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);


    end
end

%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) on the scattered CSV points.
for i = 1:length(loc)
    for j = 1
        %Intepolating data of HRotor to be used in custom mesh grid.
        h_eps2(i,j).F_u = scatteredInterpolant(h_eps2(i,j).Y, h_eps2(i,j).Z, h_eps2(i,j).U);
        h_eps2(i,j).F_v = scatteredInterpolant(h_eps2(i,j).Y, h_eps2(i,j).Z, h_eps2(i,j).V);
        h_eps2(i,j).F_w = scatteredInterpolant(h_eps2(i,j).Y, h_eps2(i,j).Z, h_eps2(i,j).W);
%         h(i,j).F_vort = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).vorticity);

        
        h_eps2p5(i,j).F_u = scatteredInterpolant(h_eps2p5(i,j).Y, h_eps2p5(i,j).Z, h_eps2p5(i,j).U);
        h_eps2p5(i,j).F_v = scatteredInterpolant(h_eps2p5(i,j).Y, h_eps2p5(i,j).Z, h_eps2p5(i,j).V);
        h_eps2p5(i,j).F_w = scatteredInterpolant(h_eps2p5(i,j).Y, h_eps2p5(i,j).Z, h_eps2p5(i,j).W);

       %Intepolating data of HRotor to be used in custom mesh grid.
        h_eps3(i,j).F_u = scatteredInterpolant(h_eps3(i,j).Y, h_eps3(i,j).Z, h_eps3(i,j).U);
        h_eps3(i,j).F_v = scatteredInterpolant(h_eps3(i,j).Y, h_eps3(i,j).Z, h_eps3(i,j).V);
        h_eps3(i,j).F_w = scatteredInterpolant(h_eps3(i,j).Y, h_eps3(i,j).Z, h_eps3(i,j).W);

       %Intepolating data of HRotor to be used in custom mesh grid.
        h_eps4(i,j).F_u = scatteredInterpolant(h_eps4(i,j).Y, h_eps4(i,j).Z, h_eps4(i,j).U);
        h_eps4(i,j).F_v = scatteredInterpolant(h_eps4(i,j).Y, h_eps4(i,j).Z, h_eps4(i,j).V);
        h_eps4(i,j).F_w = scatteredInterpolant(h_eps4(i,j).Y, h_eps4(i,j).Z, h_eps4(i,j).W);
    end 
end

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - H-Rotor
yq_h = -1.5*D_hrotor:0.005*D_hrotor:1.5*D_hrotor;  % lateral grid -1.5D..1.5D in steps of 0.005D [m]
zq_h = -1.5*D_hrotor:0.005*D_hrotor:1.5*D_hrotor;  % vertical grid, same range and spacing [m] (Z = 0 at mid-height)
[yq_h, zq_h] = meshgrid(yq_h, zq_h);

%Mesh grid for quiver plots overlay - H-Rotor
y_quiver_h = -1.5*D_hrotor: 0.125*D_hrotor: 1.5*D_hrotor;  % coarse 0.125D grid for quiver arrows [m]
z_quiver_h = -1.5*D_hrotor: 0.125*D_hrotor: 1.5*D_hrotor;
[y_quiver_h, z_quiver_h] = meshgrid(y_quiver_h, z_quiver_h);

for i = 1:length(loc)
    for j = 1

        %Creating new velocities based on mesh grid
        h_eps2(i,j).uq = h_eps2(i,j).F_u(yq_h, zq_h);
        h_eps2(i,j).vq = h_eps2(i,j).F_v(yq_h, zq_h);
        h_eps2(i,j).wq = h_eps2(i,j).F_w(yq_h, zq_h);
        [h_eps2(i,j).vortq, ] = curl(yq_h, zq_h, h_eps2(i,j).vq, h_eps2(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]

        %Creating v and w values for both rotors with interpolant      
        h_eps2(i,j).v_quiver = h_eps2(i,j).F_v(y_quiver_h, z_quiver_h);
        h_eps2(i,j).w_quiver = h_eps2(i,j).F_w(y_quiver_h, z_quiver_h);

        %Creating new velocities based on mesh grid
        h_eps2p5(i,j).uq = h_eps2p5(i,j).F_u(yq_h, zq_h);
        h_eps2p5(i,j).vq = h_eps2p5(i,j).F_v(yq_h, zq_h);
        h_eps2p5(i,j).wq = h_eps2p5(i,j).F_w(yq_h, zq_h);
        [h_eps2p5(i,j).vortq, ] = curl(yq_h, zq_h, h_eps2p5(i,j).vq, h_eps2p5(i,j).wq);

        %Creating v and w values for both rotors with interpolant      
        h_eps2p5(i,j).v_quiver = h_eps2p5(i,j).F_v(y_quiver_h, z_quiver_h);
        h_eps2p5(i,j).w_quiver = h_eps2p5(i,j).F_w(y_quiver_h, z_quiver_h);


        %Creating new velocities based on mesh grid
        h_eps3(i,j).uq = h_eps3(i,j).F_u(yq_h, zq_h);
        h_eps3(i,j).vq = h_eps3(i,j).F_v(yq_h, zq_h);
        h_eps3(i,j).wq = h_eps3(i,j).F_w(yq_h, zq_h);
        [h_eps3(i,j).vortq, ] = curl(yq_h, zq_h, h_eps3(i,j).vq, h_eps3(i,j).wq);
        
        %Creating v and w values for both rotors with interpolant      
        h_eps3(i,j).v_quiver = h_eps3(i,j).F_v(y_quiver_h, z_quiver_h);
        h_eps3(i,j).w_quiver = h_eps3(i,j).F_w(y_quiver_h, z_quiver_h);


        %Creating new velocities based on mesh grid
        h_eps4(i,j).uq = h_eps4(i,j).F_u(yq_h, zq_h);
        h_eps4(i,j).vq = h_eps4(i,j).F_v(yq_h, zq_h);
        h_eps4(i,j).wq = h_eps4(i,j).F_w(yq_h, zq_h);
        [h_eps4(i,j).vortq, ] = curl(yq_h, zq_h, h_eps4(i,j).vq, h_eps4(i,j).wq);
        
        %Creating v and w values for both rotors with interpolant      
        h_eps4(i,j).v_quiver = h_eps4(i,j).F_v(y_quiver_h, z_quiver_h);
        h_eps4(i,j).w_quiver = h_eps4(i,j).F_w(y_quiver_h, z_quiver_h);
        
    end
end


% Outputs (folder data_structures_test/ must exist).
%% Save the data as structures
save('data_structures_test/h_eps2.mat', 'h_eps2');
save('data_structures_test/h_eps2p5.mat', 'h_eps2p5');
save('data_structures_test/h_eps3.mat', 'h_eps3');
save('data_structures_test/h_eps4.mat', 'h_eps4');
save('data_structures_test/yq_h.mat', 'yq_h');
save('data_structures_test/zq_h.mat', 'zq_h');
save('data_structures_test/y_quiver_h.mat', 'y_quiver_h');
save('data_structures_test/z_quiver_h.mat', 'z_quiver_h');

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

