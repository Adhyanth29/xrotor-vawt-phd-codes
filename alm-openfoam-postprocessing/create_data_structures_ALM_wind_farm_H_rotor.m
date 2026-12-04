% create_data_structures_ALM_wind_farm_H_rotor.m
% Builds the wake-plane data structures of the H-Rotor wind-farm ALM cases WITHOUT the atmospheric boundary layer
% (folders without the '_ABL' suffix; presumably uniform inflow). Farm layout as in the JRSE 2026 paper
% (Giri Ajay & De Tavernier, 'Enhancing wake recovery in vertical-axis wind farms through blade pitching',
% J. Renewable Sustainable Energy 18, 033302, doi:10.1063/5.0315056): three synchronous H-Rotors T1-T3 in line
% at 5D spacing, cyclic lateral boundaries = infinite rows at 3D spacing, D = 160 m, AR = 1, lambda = 4.5,
% U_ref = 10 m/s, collective pitch beta = -10, 0, +10 deg. The published results use the ABL cases
% (create_data_structures_ALM_wind_farm_H_rotor_ABL.m); this script feeds plot_ALM_windfarm.m.
% Not linked to a published figure (uniform-inflow precursor of the JRSE 2026 ABL cases; link by matching case parameters only).
%
% Expected inputs (hard-coded absolute path on drive O:, folder name contains a space):
%   O:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch<beta>/hrotor_Re1p5e7_xD_<n>.csv
%   '3xinf_5Dx3D' = 3 turbines inline x infinite rows, 5D streamwise x 3D lateral spacing; xD_<n> = YZ plane at
%   X/D = n, n = 0..20 (X measured from T1, so T2 is at X/D = 5 and T3 at X/D = 10); Re1p5e7 = Re 1.5e7 of the XFOIL polars.
%   CSV column layout: see ReadALM_H_farm.m (keeps |Y| < 1.5D and |Z| < 1.5D; this symmetric window suggests that
%   Z = 0 is at the rotor centre in these cases, unlike the ABL cases where Z = 0 is the ground - not verified).
% Outputs: data_structures_farm/{h, yq_h, zq_h, y_quiver_h, z_quiver_h}.mat (MAT v7.3) and colour.mat.
%
% Struct h(i,j): i = plane (X/D = loc(i)), j = pitch case (beta = pitch(j)).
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
% Depends on: ReadALM_H_farm.m.
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the ALM + OpenFOAM data from all the data planes of the X vs H comparison - FULL SIZE GEOMETRY
clear all

%% Variables
D = 160;  % rotor diameter [m] (Huang's 8 MW H-Rotor)
AR = 1;  % aspect ratio H/D [-]
H = AR*D;  % blade height [m]
A = H*D;  % frontal area [m^2]
L = sqrt(A);  % L = sqrt(A) = D here (not used further)
U = 10;  % reference velocity U_ref [m/s] (not used further)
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
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch%g/hrotor_Re1p5e7_xD_%g.csv',pitch(j),loc(i));
        [h(i,j).U, h(i,j).V, h(i,j).W, h(i,j).UMean, h(i,j).VMean, h(i,j).WMean, ...
            h(i,j).UPrime2MeanXX, h(i,j).UPrime2MeanYY, h(i,j).UPrime2MeanZZ, ...
            h(i,j).UPrime2MeanXY, h(i,j).UPrime2MeanYZ, h(i,j).UPrime2MeanXZ, ...
            h(i,j).epsilon, h(i,j).k, h(i,j).nut, h(i,j).p, h(i,j).pMean, h(i,j).pPrime2Mean, ...
            h(i,j).X, h(i,j).Y, h(i,j).Z] = ReadALM_H_farm(filename, D, timestep_mask_h);
    end
end


%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) on the scattered CSV points.
for i = 1:length(loc)
    for j = 1:3

        %Intepolating data of HRotor to be used in custom mesh grid.
        h(i,j).F_u = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).U);
        h(i,j).F_v = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).V);
        h(i,j).F_w = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).W);
        h(i,j).F_uMean = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).UMean);
        h(i,j).F_vMean = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).VMean);
        h(i,j).F_wMean = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).WMean);
        h(i,j).F_UPrime2MeanXX = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).UPrime2MeanXX);
        h(i,j).F_UPrime2MeanYY = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).UPrime2MeanYY);
        h(i,j).F_UPrime2MeanZZ = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).UPrime2MeanZZ);
        h(i,j).F_UPrime2MeanXY = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).UPrime2MeanXY);
        h(i,j).F_UPrime2MeanYZ = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).UPrime2MeanYZ);
        h(i,j).F_UPrime2MeanXZ = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).UPrime2MeanXZ);
        h(i,j).F_epsilon = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).epsilon);
        h(i,j).F_k = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).k);
        h(i,j).F_p = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).p);
        h(i,j).F_pMean = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).pMean);
        h(i,j).F_pPrime2Mean = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).pPrime2Mean);
        h(i,j).F_nut = scatteredInterpolant(h(i,j).Y, h(i,j).Z, h(i,j).nut);
    end 
end

% 

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - H-Rotor
yq_h = -1.5*D:0.005*D:1.5*D;  % lateral grid -1.5D..1.5D in steps of 0.005D [m]
zq_h = -1.5*D:0.005*D:1.5*D;  % vertical grid, same range and spacing [m] (Z = 0 presumably at the rotor centre, see header)
[yq_h, zq_h] = meshgrid(yq_h, zq_h);

%Mesh grid for quiver plots overlay - H-Rotor
y_quiver_h = -1.5*D: 0.125*D: 1.5*D;  % coarse 0.125D grid for quiver arrows [m]
z_quiver_h = -1.5*D: 0.125*D: 1.5*D;
[y_quiver_h, z_quiver_h] = meshgrid(y_quiver_h, z_quiver_h);

for i = 1:length(loc)
    for j = 1:3
        h(i,j).uq = h(i,j).F_u(yq_h, zq_h);
        h(i,j).vq = h(i,j).F_v(yq_h, zq_h);
        h(i,j).wq = h(i,j).F_w(yq_h, zq_h);
        [h(i,j).vortq, ] = curl(yq_h, zq_h, h(i,j).vq, h(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]

        h(i,j).uqMean = h(i,j).F_uMean(yq_h, zq_h);
        h(i,j).vqMean = h(i,j).F_vMean(yq_h, zq_h);
        h(i,j).wqMean = h(i,j).F_wMean(yq_h, zq_h);

        h(i,j).uqPrime2MeanXX = h(i,j).F_UPrime2MeanXX(yq_h, zq_h);
        h(i,j).uqPrime2MeanYY = h(i,j).F_UPrime2MeanYY(yq_h, zq_h);
        h(i,j).uqPrime2MeanZZ = h(i,j).F_UPrime2MeanZZ(yq_h, zq_h);
        h(i,j).uqPrime2MeanXY = h(i,j).F_UPrime2MeanXY(yq_h, zq_h);
        h(i,j).uqPrime2MeanYZ = h(i,j).F_UPrime2MeanYZ(yq_h, zq_h);
        h(i,j).uqPrime2MeanXZ = h(i,j).F_UPrime2MeanXZ(yq_h, zq_h);

        h(i,j).pq = h(i,j).F_p(yq_h, zq_h);
        h(i,j).pqMean = h(i,j).F_pMean(yq_h, zq_h);
        h(i,j).pqPrime2Mean = h(i,j).F_pPrime2Mean(yq_h, zq_h);
        h(i,j).epsilonq = h(i,j).F_epsilon(yq_h, zq_h);
        h(i,j).nutq = h(i,j).F_nut(yq_h, zq_h);
        h(i,j).kq = h(i,j).F_k(yq_h, zq_h);

        h(i,j).v_quiver = h(i,j).F_v(y_quiver_h, z_quiver_h);
        h(i,j).w_quiver = h(i,j).F_w(y_quiver_h, z_quiver_h);
    end
end

%% Save the data as structures
% Saved with '-v7.3' (HDF5-based MAT format, needed for variables larger than 2 GB).
save('data_structures_farm/h.mat', 'h', '-v7.3');
% save('data_structures_farm/h_abl.mat', 'h_abl', '-v7.3');
save('data_structures_farm/yq_h.mat', 'yq_h', '-v7.3');
save('data_structures_farm/zq_h.mat', 'zq_h', '-v7.3');
save('data_structures_farm/y_quiver_h.mat', 'y_quiver_h', '-v7.3');
save('data_structures_farm/z_quiver_h.mat', 'z_quiver_h', '-v7.3');

%% Create colour scheme
% Colour palette (hex strings or RGB triplets) shared by the plotting scripts; saved to colour.mat in the
% working folder (overwritten by every create_* script).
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