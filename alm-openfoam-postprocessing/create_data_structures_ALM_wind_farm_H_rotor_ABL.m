% create_data_structures_ALM_wind_farm_H_rotor_ABL.m
% Main data-preparation script of the JRSE 2026 wind-farm paper (Giri Ajay & De Tavernier, 'Enhancing wake
% recovery in vertical-axis wind farms through blade pitching', J. Renewable Sustainable Energy 18, 033302,
% doi:10.1063/5.0315056). Three synchronous H-Rotors T1-T3 in line at 5D spacing (T1 at X = 0), cyclic lateral
% boundaries = infinite rows at 3D spacing, log-law ABL inflow (z0 = 1e-4 m, U_ref = 10 m/s at the rotor centre,
% TI 8 %), D = 160 m, AR = 1, rotor centre 110 m above the ground, lambda = 4.5, collective pitch beta = -10, 0,
% +10 deg. Reads the time-averaged planes, interpolates them on regular grids and saves structs for
% plot_ALM_windfarm_ABL.m and the flux / momentum functions (calculate_flux_kinetic_energy_farm.m,
% calculate_flux_Reynolds_stresses_farm.m).
%
% Expected inputs (hard-coded absolute path on drive O:, folder name contains a space):
%   O:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch<beta>_ABL/
%     hrotor_Re1p5e7_xD_<n>.csv   YZ plane at X/D = n, n = 0..20 (from T1; T2 at 5D, T3 at 10D)
%     hrotor_Re1p5e7_yD_<+-0.5>.csv  XZ side plane at Y/D = -0.5 (leeward) / +0.5 (windward)
%     hrotor_Re1p5e7_zD_<z>.csv   XY plane at Z/D = 30/160 (lower blade tips) and 190/160 (upper blade tips)
%   CSV column layout: see ReadALM_H_farm_ABL.m (keeps |Y| < 1.5D and 0 < Z < 2.5D; Z = 0 at the ground).
% Outputs (folder data_structures_farm/, MAT v7.3): h_abl, h_abl_lat, h_abl_ver and the grids yq_h_abl, zq_h_abl,
% y_quiver_h_abl, z_quiver_h_abl, xq_vertical, yq_vertical, xq_lateral, zq_lateral; plus colour.mat.
%
% Struct h_abl(i,j): i = cross-stream plane (X/D = loc(i)), j = pitch case (beta = pitch(j)).
% Struct h_abl_lat(i,j): i = 1 -> Y/D = -0.5, i = 2 -> Y/D = +0.5; h_abl_ver(i,j): i = 1 lower-tip, i = 2 upper-tip
% plane. Side and top/bottom planes bound the control volume for the lateral/vertical momentum and MKE fluxes.
% Fields filled from the reader (values at the scattered CSV sample points, column vectors):
%   U, V, W            time-averaged velocity [m/s]; X streamwise, Y lateral (Y>0 windward), Z vertical
%   UMean, VMean, WMean  OpenFOAM fieldAverage running mean of the velocity [m/s], further averaged by the reader
%   UPrime2MeanXX ... XZ  components of OpenFOAM's UPrime2Mean, the resolved velocity-fluctuation covariance
%                      <u_i' u_j'> [m^2/s^2] (resolved Reynolds stresses per unit density; the modelled
%                      nu_t-based stresses are not included); XX = <u'u'>, YY = <v'v'>, ZZ = <w'w'>, XY = <u'v'>,
%                      YZ = <v'w'>, XZ = <u'w'>
%   epsilon            k-epsilon dissipation rate [m^2/s^3] (NOT the ALM kernel width)
%   k                  modelled turbulence kinetic energy [m^2/s^2]
%   nut                eddy viscosity [m^2/s]
%   p, pMean, pPrime2Mean  kinematic pressure p/rho [m^2/s^2], its running mean and variance as named
%   X, Y, Z            sample-point coordinates [m]
% Fields added here: F_* scatteredInterpolant objects (linear interpolation, default linear extrapolation outside the
% sampled points); uq, vq, wq, uqMean, ..., uqPrime2MeanXX ... XZ, pq, pqMean, pqPrime2Mean, epsilonq, nutq, kq =
% the same quantities on the regular grid; vortq = streamwise vorticity omega_x = dW/dY - dV/dZ [1/s];
% v_quiver, w_quiver = in-plane velocities on the coarse quiver grid [m/s].
% NOTE: ReadALM_H_farm.m / ReadALM_H_farm_ABL.m read pMean and pPrime2Mean from the same CSV column as p,
% so in these structs pMean and pPrime2Mean equal p.
% Time averaging is done inside the reader: only snapshots with export time-step index > timestep_mask are used,
% consecutive snapshots are averaged pairwise and weighted by their time interval (start-up transient discarded).
% Depends on: ReadALM_H_farm_ABL.m.
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the ALM + OpenFOAM data from all the data planes of the windfarm - ABL - FULL SIZE GEOMETRY
clear all

%% Variables
D = 160;  % rotor diameter [m] (Huang's 8 MW H-Rotor)
AR = 1;  % aspect ratio H/D [-]
H = AR*D;  % blade height [m]
A = H*D;  % frontal area [m^2]
L = sqrt(A);  % L = sqrt(A) = D here (not used further)
U = 10;  % reference velocity U_ref at rotor-centre height [m/s] (not used further)
tsr = 4.5;  % tip-speed ratio lambda of T1 [-] (not used further)

%This is to filter out the initial timesteps before the flow has reached steady state
timestep_mask_h = 7;  % readers average only snapshots with time-step index > 7
%%
% Cross-stream planes: i = plane (X/D = loc(i)), j = pitch case (beta = pitch(j)).
% To read the X data
loc = 0:20;  % plane numbers in the CSV names: X/D = 0..20
pitch = -10:10:10;  % collective blade pitch beta [deg]
for i = 1:length(loc)
    for j = 1:3
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch%g_ABL/hrotor_Re1p5e7_xD_%g.csv',pitch(j),loc(i));
        [h_abl(i,j).U, h_abl(i,j).V, h_abl(i,j).W, h_abl(i,j).UMean, h_abl(i,j).VMean, h_abl(i,j).WMean, ...
            h_abl(i,j).UPrime2MeanXX, h_abl(i,j).UPrime2MeanYY, h_abl(i,j).UPrime2MeanZZ, ...
            h_abl(i,j).UPrime2MeanXY, h_abl(i,j).UPrime2MeanYZ, h_abl(i,j).UPrime2MeanXZ, ...
            h_abl(i,j).epsilon, h_abl(i,j).k, h_abl(i,j).nut, h_abl(i,j).p, h_abl(i,j).pMean, h_abl(i,j).pPrime2Mean, ...
            h_abl(i,j).X, h_abl(i,j).Y, h_abl(i,j).Z] = ReadALM_H_farm_ABL(filename, D, timestep_mask_h);
    end
end

% Side (XZ) and top/bottom (XY) planes; i indexes both 'lateral' and 'vertical' (2 entries each).
%% To read the lateral and vertical planes
lateral = [-0.5, 0.5];  % Y/D of the side planes (negative = leeward, positive = windward)
vertical = [30, D+30]/D; %30 is the height of the lower tip
pitch = -10:10:10;
for i = 1:length(lateral)
    for j = 1:3
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch%g_ABL/hrotor_Re1p5e7_yD_%g.csv',pitch(j),lateral(i));
        [h_abl_lat(i,j).U, h_abl_lat(i,j).V, h_abl_lat(i,j).W, h_abl_lat(i,j).UMean, h_abl_lat(i,j).VMean, h_abl_lat(i,j).WMean, ...
            h_abl_lat(i,j).UPrime2MeanXX, h_abl_lat(i,j).UPrime2MeanYY, h_abl_lat(i,j).UPrime2MeanZZ, ...
            h_abl_lat(i,j).UPrime2MeanXY, h_abl_lat(i,j).UPrime2MeanYZ, h_abl_lat(i,j).UPrime2MeanXZ, ...
            h_abl_lat(i,j).epsilon, h_abl_lat(i,j).k, h_abl_lat(i,j).nut, h_abl_lat(i,j).p, h_abl_lat(i,j).pMean, h_abl_lat(i,j).pPrime2Mean, ...
            h_abl_lat(i,j).X, h_abl_lat(i,j).Y, h_abl_lat(i,j).Z] = ReadALM_H_farm_ABL(filename, D, timestep_mask_h);

        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch%g_ABL/hrotor_Re1p5e7_zD_%g.csv',pitch(j),vertical(i));
        [h_abl_ver(i,j).U, h_abl_ver(i,j).V, h_abl_ver(i,j).W, h_abl_ver(i,j).UMean, h_abl_ver(i,j).VMean, h_abl_ver(i,j).WMean, ...
            h_abl_ver(i,j).UPrime2MeanXX, h_abl_ver(i,j).UPrime2MeanYY, h_abl_ver(i,j).UPrime2MeanZZ, ...
            h_abl_ver(i,j).UPrime2MeanXY, h_abl_ver(i,j).UPrime2MeanYZ, h_abl_ver(i,j).UPrime2MeanXZ, ...
            h_abl_ver(i,j).epsilon, h_abl_ver(i,j).k, h_abl_ver(i,j).nut, h_abl_ver(i,j).p, h_abl_ver(i,j).pMean, h_abl_ver(i,j).pPrime2Mean, ...
            h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).Z] = ReadALM_H_farm_ABL(filename, D, timestep_mask_h);
    end
end


%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) on the scattered CSV points.
for i = 1:length(loc)
    for j = 1:3

        %Intepolating data of HRotor to be used in custom mesh grid.
        h_abl(i,j).F_u = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).U);
        h_abl(i,j).F_v = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).V);
        h_abl(i,j).F_w = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).W);
        h_abl(i,j).F_uMean = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).UMean);
        h_abl(i,j).F_vMean = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).VMean);
        h_abl(i,j).F_wMean = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).WMean);
        h_abl(i,j).F_UPrime2MeanXX = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).UPrime2MeanXX);
        h_abl(i,j).F_UPrime2MeanYY = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).UPrime2MeanYY);
        h_abl(i,j).F_UPrime2MeanZZ = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).UPrime2MeanZZ);
        h_abl(i,j).F_UPrime2MeanXY = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).UPrime2MeanXY);
        h_abl(i,j).F_UPrime2MeanYZ = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).UPrime2MeanYZ);
        h_abl(i,j).F_UPrime2MeanXZ = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).UPrime2MeanXZ);
        h_abl(i,j).F_epsilon = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).epsilon);
        h_abl(i,j).F_k = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).k);
        % NOTE: 'h_habl' below is a typo for h_abl (undefined variable); MATLAB stops here with an error unless it
        % is corrected. Kept unchanged in this documented release.
        h_abl(i,j).F_p = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_habl(i,j).p);
        h_abl(i,j).F_pMean = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).pMean);
        h_abl(i,j).F_pPrime2Mean = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).pPrime2Mean);
        h_abl(i,j).F_nut = scatteredInterpolant(h_abl(i,j).Y, h_abl(i,j).Z, h_abl(i,j).nut);
    end 
end

%% Creating interpolant and storing with data structure - for lateral and vertical planes

% Interpolants for the side planes f(X,Z) and the top/bottom planes f(X,Y).
for i = 1:length(lateral)
    for j = 1:3

        %Intepolating data of HRotor to be used in custom mesh grid.
        h_abl_lat(i,j).F_u = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).U);
        h_abl_lat(i,j).F_v = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).V);
        h_abl_lat(i,j).F_w = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).W);
        h_abl_lat(i,j).F_uMean = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).UMean);
        h_abl_lat(i,j).F_vMean = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).VMean);
        h_abl_lat(i,j).F_wMean = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).WMean);
        h_abl_lat(i,j).F_UPrime2MeanXX = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).UPrime2MeanXX);
        h_abl_lat(i,j).F_UPrime2MeanYY = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).UPrime2MeanYY);
        h_abl_lat(i,j).F_UPrime2MeanZZ = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).UPrime2MeanZZ);
        h_abl_lat(i,j).F_UPrime2MeanXY = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).UPrime2MeanXY);
        h_abl_lat(i,j).F_UPrime2MeanYZ = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).UPrime2MeanYZ);
        h_abl_lat(i,j).F_UPrime2MeanXZ = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).UPrime2MeanXZ);
        h_abl_lat(i,j).F_epsilon = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).epsilon);
        h_abl_lat(i,j).F_k = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).k);
        h_abl_lat(i,j).F_p = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).p);
        h_abl_lat(i,j).F_pMean = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).pMean);
        h_abl_lat(i,j).F_pPrime2Mean = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).pPrime2Mean);
        h_abl_lat(i,j).F_nut = scatteredInterpolant(h_abl_lat(i,j).X, h_abl_lat(i,j).Z, h_abl_lat(i,j).nut);


        %Intepolating data of HRotor to be used in custom mesh grid.
        h_abl_ver(i,j).F_u = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).U);
        h_abl_ver(i,j).F_v = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).V);
        h_abl_ver(i,j).F_w = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).W);
        h_abl_ver(i,j).F_uMean = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).UMean);
        h_abl_ver(i,j).F_vMean = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).VMean);
        h_abl_ver(i,j).F_wMean = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).WMean);
        h_abl_ver(i,j).F_UPrime2MeanXX = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).UPrime2MeanXX);
        h_abl_ver(i,j).F_UPrime2MeanYY = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).UPrime2MeanYY);
        h_abl_ver(i,j).F_UPrime2MeanZZ = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).UPrime2MeanZZ);
        h_abl_ver(i,j).F_UPrime2MeanXY = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).UPrime2MeanXY);
        h_abl_ver(i,j).F_UPrime2MeanYZ = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).UPrime2MeanYZ);
        h_abl_ver(i,j).F_UPrime2MeanXZ = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).UPrime2MeanXZ);
        h_abl_ver(i,j).F_epsilon = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).epsilon);
        h_abl_ver(i,j).F_k = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).k);
        h_abl_ver(i,j).F_p = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).p);
        h_abl_ver(i,j).F_pMean = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).pMean);
        h_abl_ver(i,j).F_pPrime2Mean = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).pPrime2Mean);
        h_abl_ver(i,j).F_nut = scatteredInterpolant(h_abl_ver(i,j).X, h_abl_ver(i,j).Y, h_abl_ver(i,j).nut);
    end 
end

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - H-Rotor
% Cross-stream grid: Y = -1.5D..1.5D, Z = 0..2.5D above the ground, step 0.005D [m].
yq_h_abl = -1.5*D:0.005*D:1.5*D;
zq_h_abl = 0*D:0.005*D:2.5*D;
[yq_h_abl, zq_h_abl] = meshgrid(yq_h_abl, zq_h_abl);

%Mesh grid for quiver plots overlay - H-Rotor
y_quiver_h_abl = -1.5*D: 0.125*D: 1.5*D;
z_quiver_h_abl = 0*D: 0.125*D: 2.5*D;
[y_quiver_h_abl, z_quiver_h_abl] = meshgrid(y_quiver_h_abl, z_quiver_h_abl);


%ABL
for i = 1:length(loc)
    for j = 1:3
        h_abl(i,j).uq = h_abl(i,j).F_u(yq_h_abl, zq_h_abl);
        h_abl(i,j).vq = h_abl(i,j).F_v(yq_h_abl, zq_h_abl);
        h_abl(i,j).wq = h_abl(i,j).F_w(yq_h_abl, zq_h_abl);
        [h_abl(i,j).vortq, ] = curl(yq_h_abl, zq_h_abl, h_abl(i,j).vq, h_abl(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]

        h_abl(i,j).uqMean = h_abl(i,j).F_uMean(yq_h_abl, zq_h_abl);
        h_abl(i,j).vqMean = h_abl(i,j).F_vMean(yq_h_abl, zq_h_abl);
        h_abl(i,j).wqMean = h_abl(i,j).F_wMean(yq_h_abl, zq_h_abl);

        h_abl(i,j).uqPrime2MeanXX = h_abl(i,j).F_UPrime2MeanXX(yq_h_abl, zq_h_abl);
        h_abl(i,j).uqPrime2MeanYY = h_abl(i,j).F_UPrime2MeanYY(yq_h_abl, zq_h_abl);
        h_abl(i,j).uqPrime2MeanZZ = h_abl(i,j).F_UPrime2MeanZZ(yq_h_abl, zq_h_abl);
        h_abl(i,j).uqPrime2MeanXY = h_abl(i,j).F_UPrime2MeanXY(yq_h_abl, zq_h_abl);
        h_abl(i,j).uqPrime2MeanYZ = h_abl(i,j).F_UPrime2MeanYZ(yq_h_abl, zq_h_abl);
        h_abl(i,j).uqPrime2MeanXZ = h_abl(i,j).F_UPrime2MeanXZ(yq_h_abl, zq_h_abl);

        h_abl(i,j).pq = h_abl(i,j).F_p(yq_h_abl, zq_h_abl);
        h_abl(i,j).pqMean = h_abl(i,j).F_pMean(yq_h_abl, zq_h_abl);
        h_abl(i,j).pqPrime2Mean = h_abl(i,j).F_pPrime2Mean(yq_h_abl, zq_h_abl);
        h_abl(i,j).epsilonq = h_abl(i,j).F_epsilon(yq_h_abl, zq_h_abl);
        h_abl(i,j).nutq = h_abl(i,j).F_nut(yq_h_abl, zq_h_abl);
        h_abl(i,j).kq = h_abl(i,j).F_k(yq_h_abl, zq_h_abl);

        h_abl(i,j).v_quiver = h_abl(i,j).F_v(y_quiver_h_abl, z_quiver_h_abl);
        h_abl(i,j).w_quiver = h_abl(i,j).F_w(y_quiver_h_abl, z_quiver_h_abl);
    end
end

% Top/bottom (XY) planes resampled on X = -1.5D..15D (step 0.05D) x Y = -1.5D..1.5D (step 0.005D).
%% Meshgrid for the XY planes for vertical momentum inflow analysis
xq = -1.5*D:0.05*D:15*D;
yq_vertical = -1.5*D:0.005*D:1.5*D;

[xq_vertical, yq_vertical] = meshgrid(xq, yq_vertical);

for i = 1:length(lateral)
    for j = 1:3
        %Creating new velocities based on mesh grid
        h_abl_ver(i,j).uq = h_abl_ver(i,j).F_u(xq_vertical, yq_vertical);
        h_abl_ver(i,j).vq = h_abl_ver(i,j).F_v(xq_vertical, yq_vertical);
        h_abl_ver(i,j).wq = h_abl_ver(i,j).F_w(xq_vertical, yq_vertical);

        h_abl_ver(i,j).uqMean = h_abl_ver(i,j).F_uMean(xq_vertical, yq_vertical);
        h_abl_ver(i,j).vqMean = h_abl_ver(i,j).F_vMean(xq_vertical, yq_vertical);
        h_abl_ver(i,j).wqMean = h_abl_ver(i,j).F_wMean(xq_vertical, yq_vertical);

        h_abl_ver(i,j).uqPrime2MeanXX = h_abl_ver(i,j).F_UPrime2MeanXX(xq_vertical, yq_vertical);
        h_abl_ver(i,j).uqPrime2MeanYY = h_abl_ver(i,j).F_UPrime2MeanYY(xq_vertical, yq_vertical);
        h_abl_ver(i,j).uqPrime2MeanZZ = h_abl_ver(i,j).F_UPrime2MeanZZ(xq_vertical, yq_vertical);
        h_abl_ver(i,j).uqPrime2MeanXY = h_abl_ver(i,j).F_UPrime2MeanXY(xq_vertical, yq_vertical);
        h_abl_ver(i,j).uqPrime2MeanYZ = h_abl_ver(i,j).F_UPrime2MeanYZ(xq_vertical, yq_vertical);
        h_abl_ver(i,j).uqPrime2MeanXZ = h_abl_ver(i,j).F_UPrime2MeanXZ(xq_vertical, yq_vertical);

        h_abl_ver(i,j).pq = h_abl_ver(i,j).F_p(xq_vertical, yq_vertical);
        h_abl_ver(i,j).pqMean = h_abl_ver(i,j).F_pMean(xq_vertical, yq_vertical);
        h_abl_ver(i,j).pqPrime2Mean = h_abl_ver(i,j).F_pPrime2Mean(xq_vertical, yq_vertical);
        h_abl_ver(i,j).epsilonq = h_abl_ver(i,j).F_epsilon(xq_vertical, yq_vertical);
        h_abl_ver(i,j).nutq = h_abl_ver(i,j).F_nut(xq_vertical, yq_vertical);
        h_abl_ver(i,j).kq = h_abl_ver(i,j).F_k(xq_vertical, yq_vertical);
    end     
end

% Side (XZ) planes (the original title says 'vertical'; these are the lateral planes) resampled on
% X = -1.5D..15D (step 0.05D) x Z = 0..2.5D (step 0.005D).
%% Meshgrid for the XZ planes for vertical momentum inflow analysis
xq = -1.5*D:0.05*D:15*D;
zq_lateral = 0*D:0.005*D:2.5*D;

[xq_lateral, zq_lateral] = meshgrid(xq, zq_lateral);

for i = 1:length(lateral)
    for j = 1:3
        %Creating new velocities based on mesh grid
        h_abl_lat(i,j).uq = h_abl_lat(i,j).F_u(xq_lateral, zq_lateral);
        h_abl_lat(i,j).vq = h_abl_lat(i,j).F_v(xq_lateral, zq_lateral);
        h_abl_lat(i,j).wq = h_abl_lat(i,j).F_w(xq_lateral, zq_lateral);

        h_abl_lat(i,j).uqMean = h_abl_lat(i,j).F_uMean(xq_lateral, zq_lateral);
        h_abl_lat(i,j).vqMean = h_abl_lat(i,j).F_vMean(xq_lateral, zq_lateral);
        h_abl_lat(i,j).wqMean = h_abl_lat(i,j).F_wMean(xq_lateral, zq_lateral);

        h_abl_lat(i,j).uqPrime2MeanXX = h_abl_lat(i,j).F_UPrime2MeanXX(xq_lateral, zq_lateral);
        h_abl_lat(i,j).uqPrime2MeanYY = h_abl_lat(i,j).F_UPrime2MeanYY(xq_lateral, zq_lateral);
        h_abl_lat(i,j).uqPrime2MeanZZ = h_abl_lat(i,j).F_UPrime2MeanZZ(xq_lateral, zq_lateral);
        h_abl_lat(i,j).uqPrime2MeanXY = h_abl_lat(i,j).F_UPrime2MeanXY(xq_lateral, zq_lateral);
        h_abl_lat(i,j).uqPrime2MeanYZ = h_abl_lat(i,j).F_UPrime2MeanYZ(xq_lateral, zq_lateral);
        h_abl_lat(i,j).uqPrime2MeanXZ = h_abl_lat(i,j).F_UPrime2MeanXZ(xq_lateral, zq_lateral);

        h_abl_lat(i,j).pq = h_abl_lat(i,j).F_p(xq_lateral, zq_lateral);
        h_abl_lat(i,j).pqMean = h_abl_lat(i,j).F_pMean(xq_lateral, zq_lateral);
        h_abl_lat(i,j).pqPrime2Mean = h_abl_lat(i,j).F_pPrime2Mean(xq_lateral, zq_lateral);
        h_abl_lat(i,j).epsilonq = h_abl_lat(i,j).F_epsilon(xq_lateral, zq_lateral);
        h_abl_lat(i,j).nutq = h_abl_lat(i,j).F_nut(xq_lateral, zq_lateral);
        h_abl_lat(i,j).kq = h_abl_lat(i,j).F_k(xq_lateral, zq_lateral);
    end     
end

%% Save the data as structures
save('data_structures_farm/h_abl.mat', 'h_abl', '-v7.3');
save('data_structures_farm/yq_h_abl.mat', 'yq_h_abl', '-v7.3');
save('data_structures_farm/zq_h_abl.mat', 'zq_h_abl', '-v7.3');
save('data_structures_farm/y_quiver_h_abl.mat', 'y_quiver_h_abl', '-v7.3');
save('data_structures_farm/z_quiver_h_abl.mat', 'z_quiver_h_abl', '-v7.3');

%% Save the data for lateral and vertical planes
save('data_structures_farm/h_abl_lat.mat', 'h_abl_lat', '-v7.3');
save('data_structures_farm/h_abl_ver.mat', 'h_abl_ver', '-v7.3');
save('data_structures_farm/yq_vertical.mat', 'yq_vertical', '-v7.3');
save('data_structures_farm/zq_lateral.mat', 'zq_lateral', '-v7.3');
save('data_structures_farm/xq_lateral.mat', 'xq_lateral', '-v7.3');
save('data_structures_farm/xq_vertical.mat', 'xq_vertical', '-v7.3');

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