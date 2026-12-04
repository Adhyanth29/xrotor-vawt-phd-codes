% create_data_structure_X_rotor_lab_scale_eps_variation.m
% Lab-scale X-Rotor ALM sensitivity study (beta = 0): reads the wake planes for different kernel widths and
% aerodynamic sub-models, interpolates them on a regular grid and saves one struct per case for
% plot_ALM_lab_scale_X_rotor.m / plot_ALM_lab_scale_contour_epsilon_variation.m.
% Lab-scale X-Rotor ALM case: D = 0.6 m (the 0.6 m lab-scale X-Rotor ALM validation study, thesis / paper in
% preparation), U_inf = 2.7 m/s. 'Re8e4' / Re = 8e4 is the Reynolds-number tag of the CSV names (cf. the polar
% name NACA0021_Re8e4_xfoil_ncrit8 in plot_ALM_lab_scale_rotor_performance.m); it is not the operating chord
% Reynolds number: with c = 0.03 m and lambda = 5.55 set in that script, lambda*U*c/nu is about 3e4.
% Folder-name codes: eps<e> = ALM kernel width eps/Delta_grid;
% DS / NDS = dynamic-stall model on / off; FC / NFC = flow-curvature correction on / off (meanings confirmed by the
% code comments in create_data_structure_X_rotor_lab_scale_eps_variation.m); xD_<n> = YZ plane at X/D = n, n = 0..10.
% Not linked to a publication (unpublished 0.6 m lab-scale ALM study; possibly related to the PhD thesis, not confirmed).
%
% Cases read (hard-coded absolute path O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/<folder>/xrotor_Re8e4_xD_<n>.csv):
%   x_eps1          XRotor_pitch0_eps1                         eps/Delta_grid = 1
%   x_eps2          XRotor_pitch0_eps2                         eps/Delta_grid = 2 (baseline)
%   x_eps2_fc       XRotor_pitch0_eps2_NDS_FC                  flow curvature only
%   x_eps2_sheldahl XRotor_pitch0_eps2_NDS_NFC_Sheldahl_polar  Sheldahl polars, no DS, no FC
%   x_eps2_ds       XRotor_pitch0_eps2_DS_NFC                  dynamic stall only
%   x_eps2_ds_mod   XRotor_pitch0_eps2_DS_NFC_modified_polar   dynamic stall only, modified ('lower Re') polars
%   x_eps2_ds_fc    XRotor_pitch0_eps2_DS_FC                   dynamic stall and flow curvature
%   (eps3/eps4/eps5 cases are commented out.)
% Outputs: data_structures_lab_scale_test/<case>.mat for the cases above, {yq_x, zq_x, y_quiver_x, z_quiver_x}.mat
% and colour.mat. NOTE: x_eps2.mat is also written (with a different case) by
% create_data_structure_X_rotor_lab_scale.m; the script run last wins.
%
% Struct <case>(i,1): i = plane (X/D = loc(i)); one case per struct.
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
% Only U, V, W are interpolated here (k, nut, epsilon, p stay at the scattered points).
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
pitch = 0;  % single pitch case beta = 0 deg (not used in the loop)
% Loop over planes (i); j = 1 is the only index; each struct holds one simulation case.
for i = 1:length(loc)
    for j = 1
        % Kernel width eps/Delta_grid = 1 and 2 (folders without DS/FC tag: presumably no dynamic stall and no
        % flow curvature, cf. the name x_eps2_no_ds used for the same eps2 folder in the _no_ds script).
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps1/xrotor_Re8e4_xD_%g.csv',loc(i));
        [x_eps1(i,j).U, x_eps1(i,j).V, x_eps1(i,j).W, x_eps1(i,j).epsilon, x_eps1(i,j).k, x_eps1(i,j).nut, x_eps1(i,j).p, x_eps1(i,j).X, x_eps1(i,j).Y, x_eps1(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);

        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps2/xrotor_Re8e4_xD_%g.csv',loc(i));
        [x_eps2(i,j).U, x_eps2(i,j).V, x_eps2(i,j).W, x_eps2(i,j).epsilon, x_eps2(i,j).k, x_eps2(i,j).nut, x_eps2(i,j).p, x_eps2(i,j).X, x_eps2(i,j).Y, x_eps2(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);

        %Flow-curvature only
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps2_NDS_FC/xrotor_Re8e4_xD_%g.csv',loc(i));
        [x_eps2_fc(i,j).U, x_eps2_fc(i,j).V, x_eps2_fc(i,j).W, x_eps2_fc(i,j).epsilon, x_eps2_fc(i,j).k, x_eps2_fc(i,j).nut, x_eps2_fc(i,j).p, x_eps2_fc(i,j).X, x_eps2_fc(i,j).Y, x_eps2_fc(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);

        %Sheldahl-polar - no DS no FC
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps2_NDS_NFC_Sheldahl_polar/xrotor_Re8e4_xD_%g.csv',loc(i));
        [x_eps2_sheldahl(i,j).U, x_eps2_sheldahl(i,j).V, x_eps2_sheldahl(i,j).W, x_eps2_sheldahl(i,j).epsilon, x_eps2_sheldahl(i,j).k, x_eps2_sheldahl(i,j).nut, x_eps2_sheldahl(i,j).p, x_eps2_sheldahl(i,j).X, x_eps2_sheldahl(i,j).Y, x_eps2_sheldahl(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);

        %Dynamic stall only
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps2_DS_NFC/xrotor_Re8e4_xD_%g.csv',loc(i));
        [x_eps2_ds(i,j).U, x_eps2_ds(i,j).V, x_eps2_ds(i,j).W, x_eps2_ds(i,j).epsilon, x_eps2_ds(i,j).k, x_eps2_ds(i,j).nut, x_eps2_ds(i,j).p, x_eps2_ds(i,j).X, x_eps2_ds(i,j).Y, x_eps2_ds(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);

        %Dynamic stall only - lower Re
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps2_DS_NFC_modified_polar/xrotor_Re8e4_xD_%g.csv',loc(i));
        [x_eps2_ds_mod(i,j).U, x_eps2_ds_mod(i,j).V, x_eps2_ds_mod(i,j).W, x_eps2_ds_mod(i,j).epsilon, x_eps2_ds_mod(i,j).k, x_eps2_ds_mod(i,j).nut, x_eps2_ds_mod(i,j).p, x_eps2_ds_mod(i,j).X, x_eps2_ds_mod(i,j).Y, x_eps2_ds_mod(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);

        %Dynamic stall and flow curvature
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps2_DS_FC/xrotor_Re8e4_xD_%g.csv',loc(i));
        [x_eps2_ds_fc(i,j).U, x_eps2_ds_fc(i,j).V, x_eps2_ds_fc(i,j).W, x_eps2_ds_fc(i,j).epsilon, x_eps2_ds_fc(i,j).k, x_eps2_ds_fc(i,j).nut, x_eps2_ds_fc(i,j).p, x_eps2_ds_fc(i,j).X, x_eps2_ds_fc(i,j).Y, x_eps2_ds_fc(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);
        
        % filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps3/xrotor_Re8e4_xD_%g.csv',loc(i));
        % [x_eps3(i,j).U, x_eps3(i,j).V, x_eps3(i,j).W, x_eps3(i,j).epsilon, x_eps3(i,j).k, x_eps3(i,j).nut, x_eps3(i,j).p, x_eps3(i,j).X, x_eps3(i,j).Y, x_eps3(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);
        % 
        % filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps4/xrotor_Re8e4_xD_%g.csv',loc(i));
        % [x_eps4(i,j).U, x_eps4(i,j).V, x_eps4(i,j).W, x_eps4(i,j).epsilon, x_eps4(i,j).k, x_eps4(i,j).nut, x_eps4(i,j).p, x_eps4(i,j).X, x_eps4(i,j).Y, x_eps4(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);
        % 
        % filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_small/XRotor_pitch0_eps5/xrotor_Re8e4_xD_%g.csv',loc(i));
        % [x_eps5(i,j).U, x_eps5(i,j).V, x_eps5(i,j).W, x_eps5(i,j).epsilon, x_eps5(i,j).k, x_eps5(i,j).nut, x_eps5(i,j).p, x_eps5(i,j).X, x_eps5(i,j).Y, x_eps5(i,j).Z] = ReadALM_X(filename, D, timestep_mask_x);

    end
end

%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) on the scattered CSV points (the 'HRotor' labels refer
% to this X-Rotor).
for i = 1:length(loc)
    for j = 1

        %Intepolating data of HRotor to be used in custom mesh grid.
        x_eps1(i,j).F_u = scatteredInterpolant(x_eps1(i,j).Y, x_eps1(i,j).Z, x_eps1(i,j).U);
        x_eps1(i,j).F_v = scatteredInterpolant(x_eps1(i,j).Y, x_eps1(i,j).Z, x_eps1(i,j).V);
        x_eps1(i,j).F_w = scatteredInterpolant(x_eps1(i,j).Y, x_eps1(i,j).Z, x_eps1(i,j).W);

        %Intepolating data of HRotor to be used in custom mesh grid.
        x_eps2(i,j).F_u = scatteredInterpolant(x_eps2(i,j).Y, x_eps2(i,j).Z, x_eps2(i,j).U);
        x_eps2(i,j).F_v = scatteredInterpolant(x_eps2(i,j).Y, x_eps2(i,j).Z, x_eps2(i,j).V);
        x_eps2(i,j).F_w = scatteredInterpolant(x_eps2(i,j).Y, x_eps2(i,j).Z, x_eps2(i,j).W);

        %Intepolating data of HRotor to be used in custom mesh grid.
        x_eps2_fc(i,j).F_u = scatteredInterpolant(x_eps2_fc(i,j).Y, x_eps2_fc(i,j).Z, x_eps2_fc(i,j).U);
        x_eps2_fc(i,j).F_v = scatteredInterpolant(x_eps2_fc(i,j).Y, x_eps2_fc(i,j).Z, x_eps2_fc(i,j).V);
        x_eps2_fc(i,j).F_w = scatteredInterpolant(x_eps2_fc(i,j).Y, x_eps2_fc(i,j).Z, x_eps2_fc(i,j).W);

        %Intepolating data of HRotor to be used in custom mesh grid.
        x_eps2_sheldahl(i,j).F_u = scatteredInterpolant(x_eps2_sheldahl(i,j).Y, x_eps2_sheldahl(i,j).Z, x_eps2_sheldahl(i,j).U);
        x_eps2_sheldahl(i,j).F_v = scatteredInterpolant(x_eps2_sheldahl(i,j).Y, x_eps2_sheldahl(i,j).Z, x_eps2_sheldahl(i,j).V);
        x_eps2_sheldahl(i,j).F_w = scatteredInterpolant(x_eps2_sheldahl(i,j).Y, x_eps2_sheldahl(i,j).Z, x_eps2_sheldahl(i,j).W);

        %Intepolating data of HRotor to be used in custom mesh grid.
        x_eps2_ds(i,j).F_u = scatteredInterpolant(x_eps2_ds(i,j).Y, x_eps2_ds(i,j).Z, x_eps2_ds(i,j).U);
        x_eps2_ds(i,j).F_v = scatteredInterpolant(x_eps2_ds(i,j).Y, x_eps2_ds(i,j).Z, x_eps2_ds(i,j).V);
        x_eps2_ds(i,j).F_w = scatteredInterpolant(x_eps2_ds(i,j).Y, x_eps2_ds(i,j).Z, x_eps2_ds(i,j).W);

        %Intepolating data of HRotor to be used in custom mesh grid.
        x_eps2_ds_mod(i,j).F_u = scatteredInterpolant(x_eps2_ds_mod(i,j).Y, x_eps2_ds_mod(i,j).Z, x_eps2_ds_mod(i,j).U);
        x_eps2_ds_mod(i,j).F_v = scatteredInterpolant(x_eps2_ds_mod(i,j).Y, x_eps2_ds_mod(i,j).Z, x_eps2_ds_mod(i,j).V);
        x_eps2_ds_mod(i,j).F_w = scatteredInterpolant(x_eps2_ds_mod(i,j).Y, x_eps2_ds_mod(i,j).Z, x_eps2_ds_mod(i,j).W);

        %Intepolating data of HRotor to be used in custom mesh grid.
        x_eps2_ds_fc(i,j).F_u = scatteredInterpolant(x_eps2_ds_fc(i,j).Y, x_eps2_ds_fc(i,j).Z, x_eps2_ds_fc(i,j).U);
        x_eps2_ds_fc(i,j).F_v = scatteredInterpolant(x_eps2_ds_fc(i,j).Y, x_eps2_ds_fc(i,j).Z, x_eps2_ds_fc(i,j).V);
        x_eps2_ds_fc(i,j).F_w = scatteredInterpolant(x_eps2_ds_fc(i,j).Y, x_eps2_ds_fc(i,j).Z, x_eps2_ds_fc(i,j).W);

        
       %  x_eps3(i,j).F_u = scatteredInterpolant(x_eps3(i,j).Y, x_eps3(i,j).Z, x_eps3(i,j).U);
       %  x_eps3(i,j).F_v = scatteredInterpolant(x_eps3(i,j).Y, x_eps3(i,j).Z, x_eps3(i,j).V);
       %  x_eps3(i,j).F_w = scatteredInterpolant(x_eps3(i,j).Y, x_eps3(i,j).Z, x_eps3(i,j).W);
       % 
       % %Intepolating data of HRotor to be used in custom mesh grid.
       %  x_eps4(i,j).F_u = scatteredInterpolant(x_eps4(i,j).Y, x_eps4(i,j).Z, x_eps4(i,j).U);
       %  x_eps4(i,j).F_v = scatteredInterpolant(x_eps4(i,j).Y, x_eps4(i,j).Z, x_eps4(i,j).V);
       %  x_eps4(i,j).F_w = scatteredInterpolant(x_eps4(i,j).Y, x_eps4(i,j).Z, x_eps4(i,j).W);
       % 
       % %Intepolating data of HRotor to be used in custom mesh grid.
       %  x_eps5(i,j).F_u = scatteredInterpolant(x_eps5(i,j).Y, x_eps5(i,j).Z, x_eps5(i,j).U);
       %  x_eps5(i,j).F_v = scatteredInterpolant(x_eps5(i,j).Y, x_eps5(i,j).Z, x_eps5(i,j).V);
       %  x_eps5(i,j).F_w = scatteredInterpolant(x_eps5(i,j).Y, x_eps5(i,j).Z, x_eps5(i,j).W);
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
        x_eps1(i,j).uq = x_eps1(i,j).F_u(yq_x, zq_x);
        x_eps1(i,j).vq = x_eps1(i,j).F_v(yq_x, zq_x);
        x_eps1(i,j).wq = x_eps1(i,j).F_w(yq_x, zq_x);
        [x_eps1(i,j).vortq, ] = curl(yq_x, zq_x, x_eps1(i,j).vq, x_eps1(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]

        %Creating v and w values for both rotors with interpolant      
        x_eps1(i,j).v_quiver = x_eps1(i,j).F_v(y_quiver_x, z_quiver_x);
        x_eps1(i,j).w_quiver = x_eps1(i,j).F_w(y_quiver_x, z_quiver_x);


        %Creating new velocities based on mesh grid
        x_eps2(i,j).uq = x_eps2(i,j).F_u(yq_x, zq_x);
        x_eps2(i,j).vq = x_eps2(i,j).F_v(yq_x, zq_x);
        x_eps2(i,j).wq = x_eps2(i,j).F_w(yq_x, zq_x);
        [x_eps2(i,j).vortq, ] = curl(yq_x, zq_x, x_eps2(i,j).vq, x_eps2(i,j).wq);

        %Creating v and w values for both rotors with interpolant      
        x_eps2(i,j).v_quiver = x_eps2(i,j).F_v(y_quiver_x, z_quiver_x);
        x_eps2(i,j).w_quiver = x_eps2(i,j).F_w(y_quiver_x, z_quiver_x);


        %Creating new velocities based on mesh grid
        x_eps2_fc(i,j).uq = x_eps2_fc(i,j).F_u(yq_x, zq_x);
        x_eps2_fc(i,j).vq = x_eps2_fc(i,j).F_v(yq_x, zq_x);
        x_eps2_fc(i,j).wq = x_eps2_fc(i,j).F_w(yq_x, zq_x);
        [x_eps2_fc(i,j).vortq, ] = curl(yq_x, zq_x, x_eps2_fc(i,j).vq, x_eps2_fc(i,j).wq);

        %Creating v and w values for both rotors with interpolant      
        x_eps2_fc(i,j).v_quiver = x_eps2_fc(i,j).F_v(y_quiver_x, z_quiver_x);
        x_eps2_fc(i,j).w_quiver = x_eps2_fc(i,j).F_w(y_quiver_x, z_quiver_x);


        %Creating new velocities based on mesh grid
        x_eps2_sheldahl(i,j).uq = x_eps2_sheldahl(i,j).F_u(yq_x, zq_x);
        x_eps2_sheldahl(i,j).vq = x_eps2_sheldahl(i,j).F_v(yq_x, zq_x);
        x_eps2_sheldahl(i,j).wq = x_eps2_sheldahl(i,j).F_w(yq_x, zq_x);
        [x_eps2_sheldahl(i,j).vortq, ] = curl(yq_x, zq_x, x_eps2_sheldahl(i,j).vq, x_eps2_sheldahl(i,j).wq);

        %Creating v and w values for both rotors with interpolant      
        x_eps2_sheldahl(i,j).v_quiver = x_eps2_sheldahl(i,j).F_v(y_quiver_x, z_quiver_x);
        x_eps2_sheldahl(i,j).w_quiver = x_eps2_sheldahl(i,j).F_w(y_quiver_x, z_quiver_x);


        %Creating new velocities based on mesh grid
        x_eps2_ds(i,j).uq = x_eps2_ds(i,j).F_u(yq_x, zq_x);
        x_eps2_ds(i,j).vq = x_eps2_ds(i,j).F_v(yq_x, zq_x);
        x_eps2_ds(i,j).wq = x_eps2_ds(i,j).F_w(yq_x, zq_x);
        [x_eps2_ds(i,j).vortq, ] = curl(yq_x, zq_x, x_eps2_ds(i,j).vq, x_eps2_ds(i,j).wq);

        %Creating v and w values for both rotors with interpolant      
        x_eps2_ds(i,j).v_quiver = x_eps2_ds(i,j).F_v(y_quiver_x, z_quiver_x);
        x_eps2_ds(i,j).w_quiver = x_eps2_ds(i,j).F_w(y_quiver_x, z_quiver_x);


        %Creating new velocities based on mesh grid
        x_eps2_ds_mod(i,j).uq = x_eps2_ds_mod(i,j).F_u(yq_x, zq_x);
        x_eps2_ds_mod(i,j).vq = x_eps2_ds_mod(i,j).F_v(yq_x, zq_x);
        x_eps2_ds_mod(i,j).wq = x_eps2_ds_mod(i,j).F_w(yq_x, zq_x);
        [x_eps2_ds_mod(i,j).vortq, ] = curl(yq_x, zq_x, x_eps2_ds_mod(i,j).vq, x_eps2_ds_mod(i,j).wq);

        %Creating v and w values for both rotors with interpolant      
        x_eps2_ds_mod(i,j).v_quiver = x_eps2_ds_mod(i,j).F_v(y_quiver_x, z_quiver_x);
        x_eps2_ds_mod(i,j).w_quiver = x_eps2_ds_mod(i,j).F_w(y_quiver_x, z_quiver_x);


        %Creating new velocities based on mesh grid
        x_eps2_ds_fc(i,j).uq = x_eps2_ds_fc(i,j).F_u(yq_x, zq_x);
        x_eps2_ds_fc(i,j).vq = x_eps2_ds_fc(i,j).F_v(yq_x, zq_x);
        x_eps2_ds_fc(i,j).wq = x_eps2_ds_fc(i,j).F_w(yq_x, zq_x);
        [x_eps2_ds_fc(i,j).vortq, ] = curl(yq_x, zq_x, x_eps2_ds_fc(i,j).vq, x_eps2_ds_fc(i,j).wq);

        %Creating v and w values for both rotors with interpolant      
        x_eps2_ds_fc(i,j).v_quiver = x_eps2_ds_fc(i,j).F_v(y_quiver_x, z_quiver_x);
        x_eps2_ds_fc(i,j).w_quiver = x_eps2_ds_fc(i,j).F_w(y_quiver_x, z_quiver_x);


        % %Creating new velocities based on mesh grid
        % x_eps3(i,j).uq = x_eps3(i,j).F_u(yq_x, zq_x);
        % x_eps3(i,j).vq = x_eps3(i,j).F_v(yq_x, zq_x);
        % x_eps3(i,j).wq = x_eps3(i,j).F_w(yq_x, zq_x);
        % [x_eps3(i,j).vortq, ] = curl(yq_x, zq_x, x_eps3(i,j).vq, x_eps3(i,j).wq);
        % 
        % %Creating v and w values for both rotors with interpolant      
        % x_eps3(i,j).v_quiver = x_eps3(i,j).F_v(y_quiver_x, z_quiver_x);
        % x_eps3(i,j).w_quiver = x_eps3(i,j).F_w(y_quiver_x, z_quiver_x);
        % 
        % 
        % %Creating new velocities based on mesh grid
        % x_eps4(i,j).uq = x_eps4(i,j).F_u(yq_x, zq_x);
        % x_eps4(i,j).vq = x_eps4(i,j).F_v(yq_x, zq_x);
        % x_eps4(i,j).wq = x_eps4(i,j).F_w(yq_x, zq_x);
        % [x_eps4(i,j).vortq, ] = curl(yq_x, zq_x, x_eps4(i,j).vq, x_eps4(i,j).wq);
        % 
        % %Creating v and w values for both rotors with interpolant      
        % x_eps4(i,j).v_quiver = x_eps4(i,j).F_v(y_quiver_x, z_quiver_x);
        % x_eps4(i,j).w_quiver = x_eps4(i,j).F_w(y_quiver_x, z_quiver_x);
        % 
        % 
        % %Creating new velocities based on mesh grid
        % x_eps5(i,j).uq = x_eps5(i,j).F_u(yq_x, zq_x);
        % x_eps5(i,j).vq = x_eps5(i,j).F_v(yq_x, zq_x);
        % x_eps5(i,j).wq = x_eps5(i,j).F_w(yq_x, zq_x);
        % [x_eps5(i,j).vortq, ] = curl(yq_x, zq_x, x_eps5(i,j).vq, x_eps5(i,j).wq);
        % 
        % %Creating v and w values for both rotors with interpolant      
        % x_eps5(i,j).v_quiver = x_eps5(i,j).F_v(y_quiver_x, z_quiver_x);
        % x_eps5(i,j).w_quiver = x_eps5(i,j).F_w(y_quiver_x, z_quiver_x);
        
    end
end


% Outputs (folder data_structures_lab_scale_test/ must exist).
%% Save the data as structures
save('data_structures_lab_scale_test/x_eps1.mat', 'x_eps1');
save('data_structures_lab_scale_test/x_eps2.mat', 'x_eps2');
save('data_structures_lab_scale_test/x_eps2_fc.mat', 'x_eps2_fc');
save('data_structures_lab_scale_test/x_eps2_sheldahl.mat', 'x_eps2_sheldahl');
save('data_structures_lab_scale_test/x_eps2_ds.mat', 'x_eps2_ds');
save('data_structures_lab_scale_test/x_eps2_ds_mod.mat', 'x_eps2_ds_mod');
save('data_structures_lab_scale_test/x_eps2_ds_fc.mat', 'x_eps2_ds_fc');
% save('data_structures_lab_scale_test/x_eps3.mat', 'x_eps3');
% save('data_structures_lab_scale_test/x_eps4.mat', 'x_eps4');
% save('data_structures_lab_scale_test/x_eps5.mat', 'x_eps5');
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

