% create_data_structures_ALM_H_single_rotor_check.m
% Set-up checks for the wind-farm study (JRSE 2026): single H-Rotor (D = 160 m, AR = 1, lambda = 4.5, U_ref = 10 m/s)
% simulated with and without the atmospheric boundary layer and with inflow TI = 2 % or 8 %, plus two no-ABL
% variants tagged 'ZD0' and 'ZD-0.7'. Reads the cross-stream planes, interpolates them on a regular grid and
% saves one struct per case for plot_ALM_windfarm_single_turbine_tests.m.
% Not linked to a published figure; the link to JRSE 2026 rests on the matching rotor and operating parameters only (not confirmed).
%
% Cases read (hard-coded path O:/ALM-OpenFOAM/Windfarm cases/<folder>/hrotor_Re1p5e7_xD_<n>.csv, n = 0..5 = X/D):
%   h_ti8_abl    Single_rotor_ABL_TI_8           ABL inflow, TI 8 %
%   h_ti2        Single_rotor_no_ABL_TI_2        no ABL, TI 2 %
%   h_ti8        Single_rotor_no_ABL_TI_8        no ABL, TI 8 %
%   h_ti2_z0     Single_rotor_no_ABL_TI_2_ZD0    no ABL, TI 2 %, 'ZD0' = rotor placed at Z/D = 0 (author-confirmed)
%   h_ti2_abl    Single_rotor_ABL_TI_2_ZD0       ABL inflow, TI 2 %, 'ZD0'
%   h_ti2_zm0p7  Single_rotor_no_ABL_TI_2_ZD-0.7 no ABL, TI 2 %, 'ZD-0.7'
%   CSV column layout: see ReadALM_H_farm_single_turbine.m (keeps |Y| < 1.5D and 0 < Z < 2.5D).
% Outputs: data_structures_farm_test/<case>.mat for the six cases and {yq_h, zq_h, y_quiver_h, z_quiver_h}.mat
% (MAT v7.3), plus colour.mat.
%
% Struct <case>(i): i = plane (X/D = loc(i)); 1-D struct arrays (no pitch index; all cases beta = 0 presumably).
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
% (ReadALM_H_farm_single_turbine.m reads p, pMean and pPrime2Mean from separate CSV columns.)
% Time averaging is done inside the reader: only snapshots with export time-step index > timestep_mask are used,
% consecutive snapshots are averaged pairwise and weighted by their time interval (start-up transient discarded).
% The regular grid extends to Z = 3D, above the reader's 2.5D cut-off; values there are linear extrapolations.
% Depends on: ReadALM_H_farm_single_turbine.m (its internal function name is ReadALM_H_farm; MATLAB calls it by
% file name).
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the ALM + OpenFOAM data from all the data planes of the H rotor wind farms comparison - FULL SIZE GEOMETRY
clear all

%% Variables
D = 160;  % rotor diameter [m] (Huang's 8 MW H-Rotor)
AR = 1;  % aspect ratio H/D [-]
H = AR*D;  % blade height [m]
A = H*D;  % frontal area [m^2]
L = sqrt(A);  % L = sqrt(A) = D here (not used further)
U = 10;  % reference velocity [m/s] (not used further)
tsr = 4.5;  % tip-speed ratio lambda [-] (not used further)

%This is to filter out the initial timesteps before the flow has reached steady state
timestep_mask_h = 4;  % readers average only snapshots with time-step index > 4
%%
% To read the X data
% Loop over cross-stream planes i (X/D = loc(i)); one struct per simulation case.
loc = 0:5;  % plane numbers in the CSV names: X/D = 0..5
% pitch = -10:10:10;
for i = 1:length(loc)

        %ABL TI 8
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Single_rotor_ABL_TI_8/hrotor_Re1p5e7_xD_%g.csv',loc(i));
        [h_ti8_abl(i).U, h_ti8_abl(i).V, h_ti8_abl(i).W, h_ti8_abl(i).UMean, h_ti8_abl(i).VMean, h_ti8_abl(i).WMean, ...
            h_ti8_abl(i).UPrime2MeanXX, h_ti8_abl(i).UPrime2MeanYY, h_ti8_abl(i).UPrime2MeanZZ, ...
            h_ti8_abl(i).UPrime2MeanXY, h_ti8_abl(i).UPrime2MeanYZ, h_ti8_abl(i).UPrime2MeanXZ, ...
            h_ti8_abl(i).epsilon, h_ti8_abl(i).k, h_ti8_abl(i).nut, h_ti8_abl(i).p, h_ti8_abl(i).pMean, h_ti8_abl(i).pPrime2Mean, ...
            h_ti8_abl(i).X, h_ti8_abl(i).Y, h_ti8_abl(i).Z] = ReadALM_H_farm_single_turbine(filename, D, timestep_mask_h);

        % 
        %No ABL TI 2
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Single_rotor_no_ABL_TI_2/hrotor_Re1p5e7_xD_%g.csv',loc(i));
        [h_ti2(i).U, h_ti2(i).V, h_ti2(i).W, h_ti2(i).UMean, h_ti2(i).VMean, h_ti2(i).WMean, ...
            h_ti2(i).UPrime2MeanXX, h_ti2(i).UPrime2MeanYY, h_ti2(i).UPrime2MeanZZ, ...
            h_ti2(i).UPrime2MeanXY, h_ti2(i).UPrime2MeanYZ, h_ti2(i).UPrime2MeanXZ, ...
            h_ti2(i).epsilon, h_ti2(i).k, h_ti2(i).nut, h_ti2(i).p, h_ti2(i).pMean, h_ti2(i).pPrime2Mean, ...
            h_ti2(i).X, h_ti2(i).Y, h_ti2(i).Z] = ReadALM_H_farm_single_turbine(filename, D, timestep_mask_h);

        %No ABL TI 8
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Single_rotor_no_ABL_TI_8/hrotor_Re1p5e7_xD_%g.csv',loc(i));
        [h_ti8(i).U, h_ti8(i).V, h_ti8(i).W, h_ti8(i).UMean, h_ti8(i).VMean, h_ti8(i).WMean, ...
            h_ti8(i).UPrime2MeanXX, h_ti8(i).UPrime2MeanYY, h_ti8(i).UPrime2MeanZZ, ...
            h_ti8(i).UPrime2MeanXY, h_ti8(i).UPrime2MeanYZ, h_ti8(i).UPrime2MeanXZ, ...
            h_ti8(i).epsilon, h_ti8(i).k, h_ti8(i).nut, h_ti8(i).p, h_ti8(i).pMean, h_ti8(i).pPrime2Mean, ...
            h_ti8(i).X, h_ti8(i).Y, h_ti8(i).Z] = ReadALM_H_farm_single_turbine(filename, D, timestep_mask_h);

        %No ABL TI2 - Z0
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Single_rotor_no_ABL_TI_2_ZD0/hrotor_Re1p5e7_xD_%g.csv',loc(i));
        [h_ti2_z0(i).U, h_ti2_z0(i).V, h_ti2_z0(i).W, h_ti2_z0(i).UMean, h_ti2_z0(i).VMean, h_ti2_z0(i).WMean, ...
            h_ti2_z0(i).UPrime2MeanXX, h_ti2_z0(i).UPrime2MeanYY, h_ti2_z0(i).UPrime2MeanZZ, ...
            h_ti2_z0(i).UPrime2MeanXY, h_ti2_z0(i).UPrime2MeanYZ, h_ti2_z0(i).UPrime2MeanXZ, ...
            h_ti2_z0(i).epsilon, h_ti2_z0(i).k, h_ti2_z0(i).nut, h_ti2_z0(i).p, h_ti2_z0(i).pMean, h_ti2_z0(i).pPrime2Mean, ...
            h_ti2_z0(i).X, h_ti2_z0(i).Y, h_ti2_z0(i).Z] = ReadALM_H_farm_single_turbine(filename, D, timestep_mask_h);


        %ABL TI 2 - Z0
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Single_rotor_ABL_TI_2_ZD0/hrotor_Re1p5e7_xD_%g.csv',loc(i));
        [h_ti2_abl(i).U, h_ti2_abl(i).V, h_ti2_abl(i).W, h_ti2_abl(i).UMean, h_ti2_abl(i).VMean, h_ti2_abl(i).WMean, ...
            h_ti2_abl(i).UPrime2MeanXX, h_ti2_abl(i).UPrime2MeanYY, h_ti2_abl(i).UPrime2MeanZZ, ...
            h_ti2_abl(i).UPrime2MeanXY, h_ti2_abl(i).UPrime2MeanYZ, h_ti2_abl(i).UPrime2MeanXZ, ...
            h_ti2_abl(i).epsilon, h_ti2_abl(i).k, h_ti2_abl(i).nut, h_ti2_abl(i).p, h_ti2_abl(i).pMean, h_ti2_abl(i).pPrime2Mean, ...
            h_ti2_abl(i).X, h_ti2_abl(i).Y, h_ti2_abl(i).Z] = ReadALM_H_farm_single_turbine(filename, D, timestep_mask_h);

        %No ABL TI2 - Z-0.7
        filename = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Single_rotor_no_ABL_TI_2_ZD-0.7/hrotor_Re1p5e7_xD_%g.csv',loc(i));
        [h_ti2_zm0p7(i).U, h_ti2_zm0p7(i).V, h_ti2_zm0p7(i).W, h_ti2_zm0p7(i).UMean, h_ti2_zm0p7(i).VMean, h_ti2_zm0p7(i).WMean, ...
            h_ti2_zm0p7(i).UPrime2MeanXX, h_ti2_zm0p7(i).UPrime2MeanYY, h_ti2_zm0p7(i).UPrime2MeanZZ, ...
            h_ti2_zm0p7(i).UPrime2MeanXY, h_ti2_zm0p7(i).UPrime2MeanYZ, h_ti2_zm0p7(i).UPrime2MeanXZ, ...
            h_ti2_zm0p7(i).epsilon, h_ti2_zm0p7(i).k, h_ti2_zm0p7(i).nut, h_ti2_zm0p7(i).p, h_ti2_zm0p7(i).pMean, h_ti2_zm0p7(i).pPrime2Mean, ...
            h_ti2_zm0p7(i).X, h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z] = ReadALM_H_farm_single_turbine(filename, D, timestep_mask_h);
end


%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) on the scattered CSV points, one block per case.
for i = 1:length(loc)
    % for j = 1:3

        %Intepolating data of HRotor to be used in custom mesh grid.
        h_ti2_abl(i).F_u = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).U);
        h_ti2_abl(i).F_v = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).V);
        h_ti2_abl(i).F_w = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).W);
        h_ti2_abl(i).F_uMean = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).UMean);
        h_ti2_abl(i).F_vMean = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).VMean);
        h_ti2_abl(i).F_wMean = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).WMean);
        h_ti2_abl(i).F_UPrime2MeanXX = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).UPrime2MeanXX);
        h_ti2_abl(i).F_UPrime2MeanYY = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).UPrime2MeanYY);
        h_ti2_abl(i).F_UPrime2MeanZZ = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).UPrime2MeanZZ);
        h_ti2_abl(i).F_UPrime2MeanXY = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).UPrime2MeanXY);
        h_ti2_abl(i).F_UPrime2MeanYZ = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).UPrime2MeanYZ);
        h_ti2_abl(i).F_UPrime2MeanXZ = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).UPrime2MeanXZ);
        h_ti2_abl(i).F_epsilon = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).epsilon);
        h_ti2_abl(i).F_k = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).k);
        h_ti2_abl(i).F_p = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).p);
        h_ti2_abl(i).F_pMean = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).pMean);
        h_ti2_abl(i).F_pPrime2Mean = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).pPrime2Mean);
        h_ti2_abl(i).F_nut = scatteredInterpolant(h_ti2_abl(i).Y, h_ti2_abl(i).Z, h_ti2_abl(i).nut);

                %Intepolating data of HRotor to be used in custom mesh grid.
        h_ti8_abl(i).F_u = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).U);
        h_ti8_abl(i).F_v = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).V);
        h_ti8_abl(i).F_w = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).W);
        h_ti8_abl(i).F_uMean = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).UMean);
        h_ti8_abl(i).F_vMean = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).VMean);
        h_ti8_abl(i).F_wMean = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).WMean);
        h_ti8_abl(i).F_UPrime2MeanXX = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).UPrime2MeanXX);
        h_ti8_abl(i).F_UPrime2MeanYY = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).UPrime2MeanYY);
        h_ti8_abl(i).F_UPrime2MeanZZ = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).UPrime2MeanZZ);
        h_ti8_abl(i).F_UPrime2MeanXY = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).UPrime2MeanXY);
        h_ti8_abl(i).F_UPrime2MeanYZ = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).UPrime2MeanYZ);
        h_ti8_abl(i).F_UPrime2MeanXZ = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).UPrime2MeanXZ);
        h_ti8_abl(i).F_epsilon = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).epsilon);
        h_ti8_abl(i).F_k = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).k);
        h_ti8_abl(i).F_p = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).p);
        h_ti8_abl(i).F_pMean = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).pMean);
        h_ti8_abl(i).F_pPrime2Mean = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).pPrime2Mean);
        h_ti8_abl(i).F_nut = scatteredInterpolant(h_ti8_abl(i).Y, h_ti8_abl(i).Z, h_ti8_abl(i).nut);

                %Intepolating data of HRotor to be used in custom mesh grid.
        h_ti2(i).F_u = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).U);
        h_ti2(i).F_v = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).V);
        h_ti2(i).F_w = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).W);
        h_ti2(i).F_uMean = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).UMean);
        h_ti2(i).F_vMean = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).VMean);
        h_ti2(i).F_wMean = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).WMean);
        h_ti2(i).F_UPrime2MeanXX = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).UPrime2MeanXX);
        h_ti2(i).F_UPrime2MeanYY = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).UPrime2MeanYY);
        h_ti2(i).F_UPrime2MeanZZ = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).UPrime2MeanZZ);
        h_ti2(i).F_UPrime2MeanXY = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).UPrime2MeanXY);
        h_ti2(i).F_UPrime2MeanYZ = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).UPrime2MeanYZ);
        h_ti2(i).F_UPrime2MeanXZ = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).UPrime2MeanXZ);
        h_ti2(i).F_epsilon = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).epsilon);
        h_ti2(i).F_k = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).k);
        h_ti2(i).F_p = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).p);
        h_ti2(i).F_pMean = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).pMean);
        h_ti2(i).F_pPrime2Mean = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).pPrime2Mean);
        h_ti2(i).F_nut = scatteredInterpolant(h_ti2(i).Y, h_ti2(i).Z, h_ti2(i).nut);

                %Intepolating data of HRotor to be used in custom mesh grid.
        h_ti8(i).F_u = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).U);
        h_ti8(i).F_v = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).V);
        h_ti8(i).F_w = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).W);
        h_ti8(i).F_uMean = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).UMean);
        h_ti8(i).F_vMean = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).VMean);
        h_ti8(i).F_wMean = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).WMean);
        h_ti8(i).F_UPrime2MeanXX = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).UPrime2MeanXX);
        h_ti8(i).F_UPrime2MeanYY = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).UPrime2MeanYY);
        h_ti8(i).F_UPrime2MeanZZ = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).UPrime2MeanZZ);
        h_ti8(i).F_UPrime2MeanXY = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).UPrime2MeanXY);
        h_ti8(i).F_UPrime2MeanYZ = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).UPrime2MeanYZ);
        h_ti8(i).F_UPrime2MeanXZ = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).UPrime2MeanXZ);
        h_ti8(i).F_epsilon = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).epsilon);
        h_ti8(i).F_k = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).k);
        h_ti8(i).F_p = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).p);
        h_ti8(i).F_pMean = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).pMean);
        h_ti8(i).F_pPrime2Mean = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).pPrime2Mean);
        h_ti8(i).F_nut = scatteredInterpolant(h_ti8(i).Y, h_ti8(i).Z, h_ti8(i).nut);

        %Intepolating data of HRotor to be used in custom mesh grid.
        h_ti2_z0(i).F_u = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).U);
        h_ti2_z0(i).F_v = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).V);
        h_ti2_z0(i).F_w = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).W);
        h_ti2_z0(i).F_uMean = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).UMean);
        h_ti2_z0(i).F_vMean = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).VMean);
        h_ti2_z0(i).F_wMean = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).WMean);
        h_ti2_z0(i).F_UPrime2MeanXX = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).UPrime2MeanXX);
        h_ti2_z0(i).F_UPrime2MeanYY = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).UPrime2MeanYY);
        h_ti2_z0(i).F_UPrime2MeanZZ = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).UPrime2MeanZZ);
        h_ti2_z0(i).F_UPrime2MeanXY = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).UPrime2MeanXY);
        h_ti2_z0(i).F_UPrime2MeanYZ = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).UPrime2MeanYZ);
        h_ti2_z0(i).F_UPrime2MeanXZ = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).UPrime2MeanXZ);
        h_ti2_z0(i).F_epsilon = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).epsilon);
        h_ti2_z0(i).F_k = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).k);
        h_ti2_z0(i).F_p = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).p);
        h_ti2_z0(i).F_pMean = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).pMean);
        h_ti2_z0(i).F_pPrime2Mean = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).pPrime2Mean);
        h_ti2_z0(i).F_nut = scatteredInterpolant(h_ti2_z0(i).Y, h_ti2_z0(i).Z, h_ti2_z0(i).nut);

        %Intepolating data of HRotor to be used in custom mesh grid.
        h_ti2_zm0p7(i).F_u = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).U);
        h_ti2_zm0p7(i).F_v = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).V);
        h_ti2_zm0p7(i).F_w = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).W);
        h_ti2_zm0p7(i).F_uMean = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).UMean);
        h_ti2_zm0p7(i).F_vMean = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).VMean);
        h_ti2_zm0p7(i).F_wMean = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).WMean);
        h_ti2_zm0p7(i).F_UPrime2MeanXX = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).UPrime2MeanXX);
        h_ti2_zm0p7(i).F_UPrime2MeanYY = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).UPrime2MeanYY);
        h_ti2_zm0p7(i).F_UPrime2MeanZZ = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).UPrime2MeanZZ);
        h_ti2_zm0p7(i).F_UPrime2MeanXY = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).UPrime2MeanXY);
        h_ti2_zm0p7(i).F_UPrime2MeanYZ = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).UPrime2MeanYZ);
        h_ti2_zm0p7(i).F_UPrime2MeanXZ = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).UPrime2MeanXZ);
        h_ti2_zm0p7(i).F_epsilon = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).epsilon);
        h_ti2_zm0p7(i).F_k = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).k);
        h_ti2_zm0p7(i).F_p = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).p);
        h_ti2_zm0p7(i).F_pMean = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).pMean);
        h_ti2_zm0p7(i).F_pPrime2Mean = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).pPrime2Mean);
        h_ti2_zm0p7(i).F_nut = scatteredInterpolant(h_ti2_zm0p7(i).Y, h_ti2_zm0p7(i).Z, h_ti2_zm0p7(i).nut);

end

% 

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - H-Rotor
% Cross-stream grid: Y = -1.5D..1.5D, Z = 0..3D, step 0.005D [m]. Z = 0 is the ground in the ABL cases (rotor
% centre at 110 m = 0.6875D, blade tips at 30 m and 190 m); 'ZD0' / 'ZD-0.7' = rotor placed at Z/D = 0 / -0.7 (author-confirmed).
yq_h = -1.5*D:0.005*D:1.5*D;
zq_h = 0*D:0.005*D:3*D;
[yq_h, zq_h] = meshgrid(yq_h, zq_h);

%Mesh grid for quiver plots overlay - H-Rotor
y_quiver_h = -1.5*D: 0.125*D: 1.5*D;
z_quiver_h = 0*D: 0.125*D: 3*D;
[y_quiver_h, z_quiver_h] = meshgrid(y_quiver_h, z_quiver_h);

for i = 1:length(loc)
    % for j = 1:3
    % Ti 2 ABL
        h_ti2_abl(i).uq = h_ti2_abl(i).F_u(yq_h, zq_h);
        h_ti2_abl(i).vq = h_ti2_abl(i).F_v(yq_h, zq_h);
        h_ti2_abl(i).wq = h_ti2_abl(i).F_w(yq_h, zq_h);
        [h_ti2_abl(i).vortq, ] = curl(yq_h, zq_h, h_ti2_abl(i).vq, h_ti2_abl(i).wq);  % omega_x = dW/dY - dV/dZ [1/s]

        h_ti2_abl(i).uqMean = h_ti2_abl(i).F_uMean(yq_h, zq_h);
        h_ti2_abl(i).vqMean = h_ti2_abl(i).F_vMean(yq_h, zq_h);
        h_ti2_abl(i).wqMean = h_ti2_abl(i).F_wMean(yq_h, zq_h);

        h_ti2_abl(i).uqPrime2MeanXX = h_ti2_abl(i).F_UPrime2MeanXX(yq_h, zq_h);
        h_ti2_abl(i).uqPrime2MeanYY = h_ti2_abl(i).F_UPrime2MeanYY(yq_h, zq_h);
        h_ti2_abl(i).uqPrime2MeanZZ = h_ti2_abl(i).F_UPrime2MeanZZ(yq_h, zq_h);
        h_ti2_abl(i).uqPrime2MeanXY = h_ti2_abl(i).F_UPrime2MeanXY(yq_h, zq_h);
        h_ti2_abl(i).uqPrime2MeanYZ = h_ti2_abl(i).F_UPrime2MeanYZ(yq_h, zq_h);
        h_ti2_abl(i).uqPrime2MeanXZ = h_ti2_abl(i).F_UPrime2MeanXZ(yq_h, zq_h);

        h_ti2_abl(i).pq = h_ti2_abl(i).F_p(yq_h, zq_h);
        h_ti2_abl(i).pqMean = h_ti2_abl(i).F_pMean(yq_h, zq_h);
        h_ti2_abl(i).pqPrime2Mean = h_ti2_abl(i).F_pPrime2Mean(yq_h, zq_h);
        h_ti2_abl(i).epsilonq = h_ti2_abl(i).F_epsilon(yq_h, zq_h);
        h_ti2_abl(i).nutq = h_ti2_abl(i).F_nut(yq_h, zq_h);
        h_ti2_abl(i).kq = h_ti2_abl(i).F_k(yq_h, zq_h);

        h_ti2_abl(i).v_quiver = h_ti2_abl(i).F_v(y_quiver_h, z_quiver_h);
        h_ti2_abl(i).w_quiver = h_ti2_abl(i).F_w(y_quiver_h, z_quiver_h);

    %TI 8 ABL
        h_ti8_abl(i).uq = h_ti8_abl(i).F_u(yq_h, zq_h);
        h_ti8_abl(i).vq = h_ti8_abl(i).F_v(yq_h, zq_h);
        h_ti8_abl(i).wq = h_ti8_abl(i).F_w(yq_h, zq_h);
        [h_ti8_abl(i).vortq, ] = curl(yq_h, zq_h, h_ti8_abl(i).vq, h_ti8_abl(i).wq);

        h_ti8_abl(i).uqMean = h_ti8_abl(i).F_uMean(yq_h, zq_h);
        h_ti8_abl(i).vqMean = h_ti8_abl(i).F_vMean(yq_h, zq_h);
        h_ti8_abl(i).wqMean = h_ti8_abl(i).F_wMean(yq_h, zq_h);

        h_ti8_abl(i).uqPrime2MeanXX = h_ti8_abl(i).F_UPrime2MeanXX(yq_h, zq_h);
        h_ti8_abl(i).uqPrime2MeanYY = h_ti8_abl(i).F_UPrime2MeanYY(yq_h, zq_h);
        h_ti8_abl(i).uqPrime2MeanZZ = h_ti8_abl(i).F_UPrime2MeanZZ(yq_h, zq_h);
        h_ti8_abl(i).uqPrime2MeanXY = h_ti8_abl(i).F_UPrime2MeanXY(yq_h, zq_h);
        h_ti8_abl(i).uqPrime2MeanYZ = h_ti8_abl(i).F_UPrime2MeanYZ(yq_h, zq_h);
        h_ti8_abl(i).uqPrime2MeanXZ = h_ti8_abl(i).F_UPrime2MeanXZ(yq_h, zq_h);

        h_ti8_abl(i).pq = h_ti8_abl(i).F_p(yq_h, zq_h);
        h_ti8_abl(i).pqMean = h_ti8_abl(i).F_pMean(yq_h, zq_h);
        h_ti8_abl(i).pqPrime2Mean = h_ti8_abl(i).F_pPrime2Mean(yq_h, zq_h);
        h_ti8_abl(i).epsilonq = h_ti8_abl(i).F_epsilon(yq_h, zq_h);
        h_ti8_abl(i).nutq = h_ti8_abl(i).F_nut(yq_h, zq_h);
        h_ti8_abl(i).kq = h_ti8_abl(i).F_k(yq_h, zq_h);

        h_ti8_abl(i).v_quiver = h_ti8_abl(i).F_v(y_quiver_h, z_quiver_h);
        h_ti8_abl(i).w_quiver = h_ti8_abl(i).F_w(y_quiver_h, z_quiver_h);

    %TI 2 no ABL
        h_ti2(i).uq = h_ti2(i).F_u(yq_h, zq_h);
        h_ti2(i).vq = h_ti2(i).F_v(yq_h, zq_h);
        h_ti2(i).wq = h_ti2(i).F_w(yq_h, zq_h);
        [h_ti2(i).vortq, ] = curl(yq_h, zq_h, h_ti2(i).vq, h_ti2(i).wq);

        h_ti2(i).uqMean = h_ti2(i).F_uMean(yq_h, zq_h);
        h_ti2(i).vqMean = h_ti2(i).F_vMean(yq_h, zq_h);
        h_ti2(i).wqMean = h_ti2(i).F_wMean(yq_h, zq_h);

        h_ti2(i).uqPrime2MeanXX = h_ti2(i).F_UPrime2MeanXX(yq_h, zq_h);
        h_ti2(i).uqPrime2MeanYY = h_ti2(i).F_UPrime2MeanYY(yq_h, zq_h);
        h_ti2(i).uqPrime2MeanZZ = h_ti2(i).F_UPrime2MeanZZ(yq_h, zq_h);
        h_ti2(i).uqPrime2MeanXY = h_ti2(i).F_UPrime2MeanXY(yq_h, zq_h);
        h_ti2(i).uqPrime2MeanYZ = h_ti2(i).F_UPrime2MeanYZ(yq_h, zq_h);
        h_ti2(i).uqPrime2MeanXZ = h_ti2(i).F_UPrime2MeanXZ(yq_h, zq_h);

        h_ti2(i).pq = h_ti2(i).F_p(yq_h, zq_h);
        h_ti2(i).pqMean = h_ti2(i).F_pMean(yq_h, zq_h);
        h_ti2(i).pqPrime2Mean = h_ti2(i).F_pPrime2Mean(yq_h, zq_h);
        h_ti2(i).epsilonq = h_ti2(i).F_epsilon(yq_h, zq_h);
        h_ti2(i).nutq = h_ti2(i).F_nut(yq_h, zq_h);
        h_ti2(i).kq = h_ti2(i).F_k(yq_h, zq_h);

        h_ti2(i).v_quiver = h_ti2(i).F_v(y_quiver_h, z_quiver_h);
        h_ti2(i).w_quiver = h_ti2(i).F_w(y_quiver_h, z_quiver_h);

    %TI 8 no ABL
        h_ti8(i).uq = h_ti8(i).F_u(yq_h, zq_h);
        h_ti8(i).vq = h_ti8(i).F_v(yq_h, zq_h);
        h_ti8(i).wq = h_ti8(i).F_w(yq_h, zq_h);
        [h_ti8(i).vortq, ] = curl(yq_h, zq_h, h_ti8(i).vq, h_ti8(i).wq);

        h_ti8(i).uqMean = h_ti8(i).F_uMean(yq_h, zq_h);
        h_ti8(i).vqMean = h_ti8(i).F_vMean(yq_h, zq_h);
        h_ti8(i).wqMean = h_ti8(i).F_wMean(yq_h, zq_h);

        h_ti8(i).uqPrime2MeanXX = h_ti8(i).F_UPrime2MeanXX(yq_h, zq_h);
        h_ti8(i).uqPrime2MeanYY = h_ti8(i).F_UPrime2MeanYY(yq_h, zq_h);
        h_ti8(i).uqPrime2MeanZZ = h_ti8(i).F_UPrime2MeanZZ(yq_h, zq_h);
        h_ti8(i).uqPrime2MeanXY = h_ti8(i).F_UPrime2MeanXY(yq_h, zq_h);
        h_ti8(i).uqPrime2MeanYZ = h_ti8(i).F_UPrime2MeanYZ(yq_h, zq_h);
        h_ti8(i).uqPrime2MeanXZ = h_ti8(i).F_UPrime2MeanXZ(yq_h, zq_h);

        h_ti8(i).pq = h_ti8(i).F_p(yq_h, zq_h);
        h_ti8(i).pqMean = h_ti8(i).F_pMean(yq_h, zq_h);
        h_ti8(i).pqPrime2Mean = h_ti8(i).F_pPrime2Mean(yq_h, zq_h);
        h_ti8(i).epsilonq = h_ti8(i).F_epsilon(yq_h, zq_h);
        h_ti8(i).nutq = h_ti8(i).F_nut(yq_h, zq_h);
        h_ti8(i).kq = h_ti8(i).F_k(yq_h, zq_h);

        h_ti8(i).v_quiver = h_ti8(i).F_v(y_quiver_h, z_quiver_h);
        h_ti8(i).w_quiver = h_ti8(i).F_w(y_quiver_h, z_quiver_h);

        % NOTE: the comment below is copied; this block is the no-ABL TI 2 % 'ZD0' case (h_ti2_z0).
        %TI 8 ABL - Improved
        h_ti2_z0(i).uq = h_ti2_z0(i).F_u(yq_h, zq_h);
        h_ti2_z0(i).vq = h_ti2_z0(i).F_v(yq_h, zq_h);
        h_ti2_z0(i).wq = h_ti2_z0(i).F_w(yq_h, zq_h);
        [h_ti2_z0(i).vortq, ] = curl(yq_h, zq_h, h_ti2_z0(i).vq, h_ti2_z0(i).wq);

        h_ti2_z0(i).uqMean = h_ti2_z0(i).F_uMean(yq_h, zq_h);
        h_ti2_z0(i).vqMean = h_ti2_z0(i).F_vMean(yq_h, zq_h);
        h_ti2_z0(i).wqMean = h_ti2_z0(i).F_wMean(yq_h, zq_h);

        h_ti2_z0(i).uqPrime2MeanXX = h_ti2_z0(i).F_UPrime2MeanXX(yq_h, zq_h);
        h_ti2_z0(i).uqPrime2MeanYY = h_ti2_z0(i).F_UPrime2MeanYY(yq_h, zq_h);
        h_ti2_z0(i).uqPrime2MeanZZ = h_ti2_z0(i).F_UPrime2MeanZZ(yq_h, zq_h);
        h_ti2_z0(i).uqPrime2MeanXY = h_ti2_z0(i).F_UPrime2MeanXY(yq_h, zq_h);
        h_ti2_z0(i).uqPrime2MeanYZ = h_ti2_z0(i).F_UPrime2MeanYZ(yq_h, zq_h);
        h_ti2_z0(i).uqPrime2MeanXZ = h_ti2_z0(i).F_UPrime2MeanXZ(yq_h, zq_h);

        h_ti2_z0(i).pq = h_ti2_z0(i).F_p(yq_h, zq_h);
        h_ti2_z0(i).pqMean = h_ti2_z0(i).F_pMean(yq_h, zq_h);
        h_ti2_z0(i).pqPrime2Mean = h_ti2_z0(i).F_pPrime2Mean(yq_h, zq_h);
        h_ti2_z0(i).epsilonq = h_ti2_z0(i).F_epsilon(yq_h, zq_h);
        h_ti2_z0(i).nutq = h_ti2_z0(i).F_nut(yq_h, zq_h);
        h_ti2_z0(i).kq = h_ti2_z0(i).F_k(yq_h, zq_h);

        h_ti2_z0(i).v_quiver = h_ti2_z0(i).F_v(y_quiver_h, z_quiver_h);
        h_ti2_z0(i).w_quiver = h_ti2_z0(i).F_w(y_quiver_h, z_quiver_h);


        % NOTE: the comment below is copied; this block is the no-ABL TI 2 % 'ZD-0.7' case (h_ti2_zm0p7).
        %TI 8 ABL - Improved
        h_ti2_zm0p7(i).uq = h_ti2_zm0p7(i).F_u(yq_h, zq_h);
        h_ti2_zm0p7(i).vq = h_ti2_zm0p7(i).F_v(yq_h, zq_h);
        h_ti2_zm0p7(i).wq = h_ti2_zm0p7(i).F_w(yq_h, zq_h);
        [h_ti2_zm0p7(i).vortq, ] = curl(yq_h, zq_h, h_ti2_zm0p7(i).vq, h_ti2_zm0p7(i).wq);

        h_ti2_zm0p7(i).uqMean = h_ti2_zm0p7(i).F_uMean(yq_h, zq_h);
        h_ti2_zm0p7(i).vqMean = h_ti2_zm0p7(i).F_vMean(yq_h, zq_h);
        h_ti2_zm0p7(i).wqMean = h_ti2_zm0p7(i).F_wMean(yq_h, zq_h);

        h_ti2_zm0p7(i).uqPrime2MeanXX = h_ti2_zm0p7(i).F_UPrime2MeanXX(yq_h, zq_h);
        h_ti2_zm0p7(i).uqPrime2MeanYY = h_ti2_zm0p7(i).F_UPrime2MeanYY(yq_h, zq_h);
        h_ti2_zm0p7(i).uqPrime2MeanZZ = h_ti2_zm0p7(i).F_UPrime2MeanZZ(yq_h, zq_h);
        h_ti2_zm0p7(i).uqPrime2MeanXY = h_ti2_zm0p7(i).F_UPrime2MeanXY(yq_h, zq_h);
        h_ti2_zm0p7(i).uqPrime2MeanYZ = h_ti2_zm0p7(i).F_UPrime2MeanYZ(yq_h, zq_h);
        h_ti2_zm0p7(i).uqPrime2MeanXZ = h_ti2_zm0p7(i).F_UPrime2MeanXZ(yq_h, zq_h);

        h_ti2_zm0p7(i).pq = h_ti2_zm0p7(i).F_p(yq_h, zq_h);
        h_ti2_zm0p7(i).pqMean = h_ti2_zm0p7(i).F_pMean(yq_h, zq_h);
        h_ti2_zm0p7(i).pqPrime2Mean = h_ti2_zm0p7(i).F_pPrime2Mean(yq_h, zq_h);
        h_ti2_zm0p7(i).epsilonq = h_ti2_zm0p7(i).F_epsilon(yq_h, zq_h);
        h_ti2_zm0p7(i).nutq = h_ti2_zm0p7(i).F_nut(yq_h, zq_h);
        h_ti2_zm0p7(i).kq = h_ti2_zm0p7(i).F_k(yq_h, zq_h);

        h_ti2_zm0p7(i).v_quiver = h_ti2_zm0p7(i).F_v(y_quiver_h, z_quiver_h);
        h_ti2_zm0p7(i).w_quiver = h_ti2_zm0p7(i).F_w(y_quiver_h, z_quiver_h);
    % end   
end

%% Save the data as structures
% Outputs (folder data_structures_farm_test/ must exist), MAT v7.3.
save('data_structures_farm_test/h_ti2_abl.mat', 'h_ti2_abl', '-v7.3');
save('data_structures_farm_test/h_ti8_abl.mat', 'h_ti8_abl', '-v7.3');
save('data_structures_farm_test/h_ti2_z0.mat', 'h_ti2_z0', '-v7.3');
save('data_structures_farm_test/h_ti2_zm0p7.mat', 'h_ti2_zm0p7', '-v7.3');
save('data_structures_farm_test/h_ti2.mat', 'h_ti2', '-v7.3');
save('data_structures_farm_test/h_ti8.mat', 'h_ti8', '-v7.3');
save('data_structures_farm_test/yq_h.mat', 'yq_h', '-v7.3');
save('data_structures_farm_test/zq_h.mat', 'zq_h', '-v7.3');
save('data_structures_farm_test/y_quiver_h.mat', 'y_quiver_h', '-v7.3');
save('data_structures_farm_test/z_quiver_h.mat', 'z_quiver_h', '-v7.3');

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