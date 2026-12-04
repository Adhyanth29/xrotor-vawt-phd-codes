% create_data_structures_XvH_full.m
% Main data-preparation script of the Phys. Fluids 2024 paper (Giri Ajay & Simao Ferreira, 'A numerical
% investigation of wake recovery for an H- and X-shaped vertical-axis wind turbine with wake control strategies',
% Phys. Fluids 36, 127161, doi:10.1063/5.0244810). Reads the time-averaged ALM wake planes of the full-scale
% X-Rotor (D = 150 m) and the equivalent H-Rotor (D = 122.55 m, same A = 12 870 m^2, AR = 0.857, lambda = 4, C_T)
% for beta = -10, 0, +10 deg, interpolates them on regular grids and saves struct arrays for
% plotting_ALM_X_vs_H.m / plotting_ALM_full_lower_pitched.m and the wake-centre, available-power, momentum-budget
% and MKE-flux functions (calculate_*.m).
%
% Expected inputs (hard-coded absolute paths on drive O:):
%   X-Rotor: O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P<beta>_lowerP<beta>_epsilon2_turb_refined_corrected/
%   H-Rotor: O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P<beta>_full_new_epsilon5_turb_refined/
%   Folder names: P<beta> = upper-blade pitch [deg], lowerP<beta> = lower-blade pitch (same value), epsilon2 /
%   epsilon5 = ALM Gaussian kernel width eps/Delta_grid = 2 (X) and 5 (H) at Delta_grid = D/40 (paper Sec. II and
%   Appendix A); 'turb_refined' = turbine with refined blade elements and 'corrected' = corrected values (case re-run
%   with corrections) - both per the author's recollection.
%   Files: <rotor>_Re1.5e7_xL_<n>.csv  cross-stream YZ plane at X/L = n, n = 0..10, L = sqrt(A) = 113.4 m
%          <rotor>_Re1.5e7_yD_<+-0.5>.csv  XZ plane at Y/D = -0.5 (leeward side) / +0.5 (windward side)
%          <rotor>_Re1.5e7_zD_<z>.csv  XY plane at Z/D = z (bottom / top of the rotor); note that each rotor uses
%          its own D (150 m / 122.55 m) for Y/D and Z/D, while X/L uses the common L
%   (<rotor> = xrotor or hvawt; Re1.5e7 = chord Reynolds number of the polars).
% Outputs (folder data_structures_comparison/): x, h, x_lateral, h_lateral, x_vertical, h_vertical and all grids
% (yq_*, zq_*, y_quiver_*, z_quiver_*, xq_lateral_*, zq_lateral_*, xq_vertical_*, yq_vertical_*), plus colour.mat.
%
% Struct x(i,j) / h(i,j): i = cross-stream plane (X/L = loc(i)), j = pitch case (beta = pitch(j)).
% Struct *_lateral(i,j): i = 1 -> Y/D = -0.5, i = 2 -> Y/D = +0.5; *_vertical(i,j): i = 1 bottom, i = 2 top plane.
% The side (XZ) and top/bottom (XY) planes bound the control volume used for the lateral/vertical momentum and
% mean-kinetic-energy flux analysis (paper Secs. III E-F, surfaces S1-S4).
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
%   Coordinates: rotor centred at X = Y = 0; Z = 0 at the cross-beam (X-Rotor) or mid-height (H-Rotor).
% Grids are dimensional [m] and scaled per rotor with its own D; plotting scripts normalise by D or L and U_inf.
% Depends on: ReadALM_X.m, ReadALM_H.m.
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the ALM + OpenFOAM data from all the data planes of the X vs H comparison - FULL SIZE GEOMETRY
clear all

%% Variables
D_xrotor = 150;  % X-Rotor diameter at the blade tips [m]
D_hrotor = 122.55;  % H-Rotor diameter [m], scaled to the X-Rotor's A, AR, lambda and C_T
A = 12870;  % frontal area A of both rotors [m^2]
AR = 0.8570;  % aspect ratio AR = H/D of both rotors [-]
H_hrotor = AR*D_hrotor;  % H-Rotor blade height [m]
H_xrotor = AR*D_xrotor;  % X-Rotor height from lower to upper blade tip [m]
L = sqrt(A);  % characteristic streamwise length scale L = sqrt(A) = 113.4 m (planes at X/L)
U = 12;  % freestream velocity U_inf [m/s] (not used further in this script)
timestep_mask_x = 6;   %This is to filter out the initial timesteps before the flow has reached steady state
timestep_mask_h = 6;
%%
% Cross-stream planes: i = plane (X/L = loc(i)), j = pitch case (beta = pitch(j)).
% To read the X data
loc = 0:10;  % plane numbers in the CSV names: X/L = 0..10
pitch = -10:10:10;  % blade pitch offsets beta [deg]
for i = 1:length(loc)
    for j = 1:3
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon2_turb_refined_corrected/xrotor_Re1.5e7_xL_%g.csv',pitch(j),pitch(j),loc(i));
        [x(i,j).U, x(i,j).V, x(i,j).W, x(i,j).epsilon, x(i,j).k, x(i,j).nut, x(i,j).p, x(i,j).X, x(i,j).Y, x(i,j).Z] = ReadALM_X(filename, D_xrotor, timestep_mask_x);

        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_new_epsilon5_turb_refined/hvawt_Re1.5e7_xL_%g.csv',pitch(j),loc(i));
        [h(i,j).U, h(i,j).V, h(i,j).W, h(i,j).epsilon, h(i,j).k, h(i,j).nut, h(i,j).p, h(i,j).X, h(i,j).Y, h(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);
    end
end

% Side planes (XZ, normal to Y) at Y/D = -0.5 and +0.5: lateral faces of the control volume.
%% To read the lateral planes
lateral = [-0.5, 0.5];  % Y/D of the side planes (negative = leeward, positive = windward)
pitch = -10:10:10;
for i = 1:length(lateral)
    for j = 1:3
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon2_turb_refined_corrected/xrotor_Re1.5e7_yD_%g.csv',pitch(j),pitch(j),lateral(i));
        [x_lateral(i,j).U, x_lateral(i,j).V, x_lateral(i,j).W, x_lateral(i,j).epsilon, x_lateral(i,j).k, x_lateral(i,j).nut, x_lateral(i,j).p, x_lateral(i,j).X, x_lateral(i,j).Y, x_lateral(i,j).Z] = ReadALM_X(filename, D_xrotor, timestep_mask_x);

        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_new_epsilon5_turb_refined/hvawt_Re1.5e7_yD_%g.csv',pitch(j),lateral(i));
        [h_lateral(i,j).U, h_lateral(i,j).V, h_lateral(i,j).W, h_lateral(i,j).epsilon, h_lateral(i,j).k, h_lateral(i,j).nut, h_lateral(i,j).p, h_lateral(i,j).X, h_lateral(i,j).Y, h_lateral(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);
    end
end

% Top/bottom planes (XY, normal to Z): vertical faces of the control volume.
%% To read the vertical planes
vertical = [-AR/2, AR/2];  % Z/D of the H-Rotor top/bottom planes = +-H/(2D)
% Z/D of the X-Rotor planes: approx. lower and upper blade-tip heights relative to the cross-beam
% (65.3 m*cos50deg/150 m = 0.280 and 100 m*cos30deg/150 m = 0.577); the author chose them as the bottom and top planes around
% the blade-tip heights (author-confirmed). They add up to 0.8569 = AR, i.e. the two planes are H_xrotor = AR*D apart.
xrotor_vertical_locations = [-0.2806, 0.5763];  %These are hard coded as they are assymetric with respect to the vertical axis - also for simplicity
pitch = -10:10:10;
for i = 1:length(vertical)
    for j = 1:3
        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon2_turb_refined_corrected/xrotor_Re1.5e7_zD_%g.csv',pitch(j),pitch(j),xrotor_vertical_locations(i));
        [x_vertical(i,j).U, x_vertical(i,j).V, x_vertical(i,j).W, x_vertical(i,j).epsilon, x_vertical(i,j).k, x_vertical(i,j).nut, x_vertical(i,j).p, x_vertical(i,j).X, x_vertical(i,j).Y, x_vertical(i,j).Z] = ReadALM_X(filename, D_xrotor, timestep_mask_x);

        filename = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_new_epsilon5_turb_refined/hvawt_Re1.5e7_zD_%g.csv',pitch(j),vertical(i));
        [h_vertical(i,j).U, h_vertical(i,j).V, h_vertical(i,j).W, h_vertical(i,j).epsilon, h_vertical(i,j).k, h_vertical(i,j).nut, h_vertical(i,j).p, h_vertical(i,j).X, h_vertical(i,j).Y, h_vertical(i,j).Z] = ReadALM_H(filename, D_hrotor, timestep_mask_h);
    end
end


% F_* = scatteredInterpolant objects on the scattered CSV points: f(Y,Z) for cross-stream planes,
% f(X,Z) for the side planes and f(X,Y) for the top/bottom planes.
%% Creating interpolant and storing with data structure

for i = 1:length(loc)
    for j = 1:3

        %Intepolating data of XRotor to be used in custom mesh grid.
        x(i,j).F_u = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).U);
        x(i,j).F_v = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).V);
        x(i,j).F_w = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).W);
        x(i,j).F_epsilon = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).epsilon);
        x(i,j).F_k = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).k);
        x(i,j).F_p = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).p);
        x(i,j).F_nut = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).nut);

        %Intepolating data of HRotor to be used in custom mesh grid.
        h(i,j).F_u = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).U);
        h(i,j).F_v = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).V);
        h(i,j).F_w = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).W);
        h(i,j).F_epsilon = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).epsilon);
        h(i,j).F_k = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).k);
        h(i,j).F_p = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).p);
        h(i,j).F_nut = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).nut);
    end 
end

for i = 1:length(lateral)
    for j = 1:3

        %Intepolating data of XRotor for the lateral planes to be used in custom mesh grid.
        x_lateral(i,j).F_u = scatteredInterpolant(x_lateral(i,j).X, x_lateral(i,j).Z, x_lateral(i,j).U);
        x_lateral(i,j).F_v = scatteredInterpolant(x_lateral(i,j).X, x_lateral(i,j).Z, x_lateral(i,j).V);
        x_lateral(i,j).F_w = scatteredInterpolant(x_lateral(i,j).X, x_lateral(i,j).Z, x_lateral(i,j).W);
        x_lateral(i,j).F_epsilon = scatteredInterpolant(x_lateral(i,j).X, x_lateral(i,j).Z, x_lateral(i,j).epsilon);
        x_lateral(i,j).F_k = scatteredInterpolant(x_lateral(i,j).X, x_lateral(i,j).Z, x_lateral(i,j).k);
        x_lateral(i,j).F_p = scatteredInterpolant(x_lateral(i,j).X, x_lateral(i,j).Z, x_lateral(i,j).p);
        x_lateral(i,j).F_nut = scatteredInterpolant(x_lateral(i,j).X, x_lateral(i,j).Z, x_lateral(i,j).nut);

        %Intepolating data of XRotor for the vertical planes to be used in custom mesh grid.
        x_vertical(i,j).F_u = scatteredInterpolant(x_vertical(i,j).X, x_vertical(i,j).Y, x_vertical(i,j).U);
        x_vertical(i,j).F_v = scatteredInterpolant(x_vertical(i,j).X, x_vertical(i,j).Y, x_vertical(i,j).V);
        x_vertical(i,j).F_w = scatteredInterpolant(x_vertical(i,j).X, x_vertical(i,j).Y, x_vertical(i,j).W);
        x_vertical(i,j).F_epsilon = scatteredInterpolant(x_vertical(i,j).X, x_vertical(i,j).Y, x_vertical(i,j).epsilon);
        x_vertical(i,j).F_k = scatteredInterpolant(x_vertical(i,j).X, x_vertical(i,j).Y, x_vertical(i,j).k);
        x_vertical(i,j).F_p = scatteredInterpolant(x_vertical(i,j).X, x_vertical(i,j).Y, x_vertical(i,j).p);
        x_vertical(i,j).F_nut = scatteredInterpolant(x_vertical(i,j).X, x_vertical(i,j).Y, x_vertical(i,j).nut);

        %Intepolating data of HRotor for the lateral planes to be used in custom mesh grid.
        h_lateral(i,j).F_u = scatteredInterpolant(h_lateral(i,j).X, h_lateral(i,j).Z, h_lateral(i,j).U);
        h_lateral(i,j).F_v = scatteredInterpolant(h_lateral(i,j).X, h_lateral(i,j).Z, h_lateral(i,j).V);
        h_lateral(i,j).F_w = scatteredInterpolant(h_lateral(i,j).X, h_lateral(i,j).Z, h_lateral(i,j).W);
        h_lateral(i,j).F_epsilon = scatteredInterpolant(h_lateral(i,j).X, h_lateral(i,j).Z, h_lateral(i,j).epsilon);
        h_lateral(i,j).F_k = scatteredInterpolant(h_lateral(i,j).X, h_lateral(i,j).Z, h_lateral(i,j).k);
        h_lateral(i,j).F_p = scatteredInterpolant(h_lateral(i,j).X, h_lateral(i,j).Z, h_lateral(i,j).p);
        h_lateral(i,j).F_nut = scatteredInterpolant(h_lateral(i,j).X, h_lateral(i,j).Z, h_lateral(i,j).nut);

        %Intepolating data of HRotor for the vertical planes to be used in custom mesh grid.
        h_vertical(i,j).F_u = scatteredInterpolant(h_vertical(i,j).X, h_vertical(i,j).Y, h_vertical(i,j).U);
        h_vertical(i,j).F_v = scatteredInterpolant(h_vertical(i,j).X, h_vertical(i,j).Y, h_vertical(i,j).V);
        h_vertical(i,j).F_w = scatteredInterpolant(h_vertical(i,j).X, h_vertical(i,j).Y, h_vertical(i,j).W);
        h_vertical(i,j).F_epsilon = scatteredInterpolant(h_vertical(i,j).X, h_vertical(i,j).Y, h_vertical(i,j).epsilon);
        h_vertical(i,j).F_k = scatteredInterpolant(h_vertical(i,j).X, h_vertical(i,j).Y, h_vertical(i,j).k);
        h_vertical(i,j).F_p = scatteredInterpolant(h_vertical(i,j).X, h_vertical(i,j).Y, h_vertical(i,j).p);
        h_vertical(i,j).F_nut = scatteredInterpolant(h_vertical(i,j).X, h_vertical(i,j).Y, h_vertical(i,j).nut);

    end
end

%% Creating custom meshgrid and interpolating values for the new meshgrid

% Regular grids, dimensional [m]; X-Rotor grids scale with D_xrotor, H-Rotor grids with D_hrotor.
%Mesh grid - X-Rotor
yq_x = -1.5*D_xrotor:0.005*D_xrotor:1.5*D_xrotor;  % lateral grid -1.5D..1.5D in steps of 0.005D (601 points) [m]
zq_x = -1.5*D_xrotor:0.005*D_xrotor:1.5*D_xrotor;  % vertical grid [m]; Z = 0 at the cross-beam
[yq_x, zq_x] = meshgrid(yq_x, zq_x);

%Mesh grid for quiver plots overlay - X-Rotor
y_quiver_x = -1.5*D_xrotor: 0.125*D_xrotor: 1.5*D_xrotor;  % coarse 0.125D grid for quiver arrows [m]
z_quiver_x = -1.5*D_xrotor: 0.125*D_xrotor: 1.5*D_xrotor;
[y_quiver_x, z_quiver_x] = meshgrid(y_quiver_x, z_quiver_x);


%Mesh grid - H-Rotor
yq_h = -1.5*D_hrotor:0.005*D_hrotor:1.5*D_hrotor;
zq_h = -1.5*D_hrotor:0.005*D_hrotor:1.5*D_hrotor;
[yq_h, zq_h] = meshgrid(yq_h, zq_h);

%Mesh grid for quiver plots overlay - H-Rotor
y_quiver_h = -1.5*D_hrotor: 0.125*D_hrotor: 1.5*D_hrotor;
z_quiver_h = -1.5*D_hrotor: 0.125*D_hrotor: 1.5*D_hrotor;
[y_quiver_h, z_quiver_h] = meshgrid(y_quiver_h, z_quiver_h);

for i = 1:length(loc)
    for j = 1:3

        %Creating new velocities based on mesh grid
        x(i,j).uq = x(i,j).F_u(yq_x, zq_x);
        x(i,j).vq = x(i,j).F_v(yq_x, zq_x);
        x(i,j).wq = x(i,j).F_w(yq_x, zq_x);
        [x(i,j).vortq, ] = curl(yq_x, zq_x, x(i,j).vq, x(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]
        x(i,j).pq = x(i,j).F_p(yq_x, zq_x);
        x(i,j).epsilonq = x(i,j).F_epsilon(yq_x, zq_x);
        x(i,j).nutq = x(i,j).F_nut(yq_x, zq_x);
        x(i,j).kq = x(i,j).F_k(yq_x, zq_x);

        h(i,j).uq = h(i,j).F_u(yq_h, zq_h);
        h(i,j).vq = h(i,j).F_v(yq_h, zq_h);
        h(i,j).wq = h(i,j).F_w(yq_h, zq_h);
        [h(i,j).vortq, ] = curl(yq_h, zq_h, h(i,j).vq, h(i,j).wq);  % omega_x of the H-Rotor [1/s]
        h(i,j).pq = h(i,j).F_p(yq_h, zq_h);
        h(i,j).epsilonq = h(i,j).F_epsilon(yq_h, zq_h);
        h(i,j).nutq = h(i,j).F_nut(yq_h, zq_h);
        h(i,j).kq = h(i,j).F_k(yq_h, zq_h);
        

        %Creating v and w values for both rotors with interpolant
        x(i,j).v_quiver = x(i,j).F_v(y_quiver_x, z_quiver_x);
        x(i,j).w_quiver = x(i,j).F_w(y_quiver_x, z_quiver_x);
        
        h(i,j).v_quiver = h(i,j).F_v(y_quiver_h, z_quiver_h);
        h(i,j).w_quiver = h(i,j).F_w(y_quiver_h, z_quiver_h);
        
    end
end

% XY (top/bottom) planes resampled on X = -1.5L..10L (step 0.05L) x Y = -1.5D..1.5D (step 0.005D).
% The loops below use length(lateral) for the vertical planes too (both have 2 entries).
%% Meshgrid for the XY planes for vertical momentum inflow analysis
xq = -1.5*L:0.05*L:10*L;  % streamwise grid -1.5L..10L in steps of 0.05L [m]
yq_vertical_x = -1.5*D_xrotor:0.005*D_xrotor:1.5*D_xrotor;
yq_vertical_h = -1.5*D_hrotor:0.005*D_hrotor:1.5*D_hrotor;

[xq_vertical_x, yq_vertical_x] = meshgrid(xq, yq_vertical_x);
[xq_vertical_h, yq_vertical_h] = meshgrid(xq, yq_vertical_h);

for i = 1:length(lateral)
    for j = 1:3

        %Creating new velocities based on mesh grid
        x_vertical(i,j).uq = x_vertical(i,j).F_u(xq_vertical_x, yq_vertical_x);
        x_vertical(i,j).vq = x_vertical(i,j).F_v(xq_vertical_x, yq_vertical_x);
        x_vertical(i,j).wq = x_vertical(i,j).F_w(xq_vertical_x, yq_vertical_x);

        %Creating new velocities based on mesh grid
        h_vertical(i,j).uq = h_vertical(i,j).F_u(xq_vertical_h, yq_vertical_h);
        h_vertical(i,j).vq = h_vertical(i,j).F_v(xq_vertical_h, yq_vertical_h);
        h_vertical(i,j).wq = h_vertical(i,j).F_w(xq_vertical_h, yq_vertical_h);
    end     
end

% XZ (side) planes resampled on X = -1.5L..10L x Z = -1.5D..1.5D (step 0.005D).
%% Meshgrid for the XZ planes for lateral momentum inflow analysis
zq_lateral_x = -1.5*D_xrotor:0.005*D_xrotor:1.5*D_xrotor;
zq_lateral_h = -1.5*D_hrotor:0.005*D_hrotor:1.5*D_hrotor;

[xq_lateral_x, zq_lateral_x] = meshgrid(xq, zq_lateral_x);
[xq_lateral_h, zq_lateral_h] = meshgrid(xq, zq_lateral_h);

for i = 1:length(lateral)
    for j = 1:3

        %Creating new velocities based on mesh grid
        x_lateral(i,j).uq = x_lateral(i,j).F_u(xq_lateral_x, zq_lateral_x);
        x_lateral(i,j).vq = x_lateral(i,j).F_v(xq_lateral_x, zq_lateral_x);
        x_lateral(i,j).wq = x_lateral(i,j).F_w(xq_lateral_x, zq_lateral_x);

        %Creating new velocities based on mesh grid
        h_lateral(i,j).uq = h_lateral(i,j).F_u(xq_lateral_h, zq_lateral_h);
        h_lateral(i,j).vq = h_lateral(i,j).F_v(xq_lateral_h, zq_lateral_h);
        h_lateral(i,j).wq = h_lateral(i,j).F_w(xq_lateral_h, zq_lateral_h);
    end     
end

% Cross-stream plane structures and grids.
%% Save the data as structures
save('data_structures_comparison/x.mat', 'x');
save('data_structures_comparison/h.mat', 'h');
save('data_structures_comparison/yq_x.mat', 'yq_x');
save('data_structures_comparison/zq_x.mat', 'zq_x');
save('data_structures_comparison/y_quiver_x.mat', 'y_quiver_x');
save('data_structures_comparison/z_quiver_x.mat', 'z_quiver_x');
save('data_structures_comparison/yq_h.mat', 'yq_h');
save('data_structures_comparison/zq_h.mat', 'zq_h');
save('data_structures_comparison/y_quiver_h.mat', 'y_quiver_h');
save('data_structures_comparison/z_quiver_h.mat', 'z_quiver_h');

%% Save data structures for the vertical and lateral planes
save('data_structures_comparison/x_lateral.mat', 'x_lateral');
save('data_structures_comparison/x_vertical.mat', 'x_vertical');
save('data_structures_comparison/h_lateral.mat', 'h_lateral');
save('data_structures_comparison/h_vertical.mat', 'h_vertical');

save('data_structures_comparison/xq_lateral_x.mat', 'xq_lateral_x');
save('data_structures_comparison/zq_lateral_x.mat', 'zq_lateral_x');
save('data_structures_comparison/xq_vertical_x.mat', 'xq_vertical_x');
save('data_structures_comparison/yq_vertical_x.mat', 'yq_vertical_x');

save('data_structures_comparison/xq_lateral_h.mat', 'xq_lateral_h');
save('data_structures_comparison/zq_lateral_h.mat', 'zq_lateral_h');
save('data_structures_comparison/xq_vertical_h.mat', 'xq_vertical_h');
save('data_structures_comparison/yq_vertical_h.mat', 'yq_vertical_h');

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
colour.black = '#000000';
colour.light_grey = [0.6, 0.6, 0.6];
save('colour.mat', 'colour');

