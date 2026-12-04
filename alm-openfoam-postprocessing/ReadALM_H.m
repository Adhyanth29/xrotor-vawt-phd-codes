% ReadALM_H.m - read one ParaView-exported CSV slice of an ALM (turbinesFoam/OpenFOAM, pimpleFoam URANS) case
% and return time-averaged fields at the slice points. Used for the H-Rotor (identical to ReadALM_X.m apart from
% comments, so callers use either for any rotor).
% [U, V, W, epsilon, k, nut, p, X, Y, Z] = ReadALM_H(filename, D, timestep_mask)
%   filename : path of a CSV exported from ParaView (SaveData with AddTimeStep/AddTime, all time steps; see
%              save_csv_flowfield.py). Column layout assumed: 1 TimeStep index, 2 Time [s], 3-5 X Y Z [m],
%              6-8 U [m/s], 9 epsilon, 13 k, 14 nut, 15 p (columns 10-12 not read, 16+ vorticity not read).
%   D        : rotor diameter [m]; only points with -1.5D < Y < 1.5D and -1.5D < Z < 1.5D are kept (crop to the
%              region of interest; fine for Y-Z cross planes as well as X-Z (Y = +/-D/2) and X-Y planes)
%   timestep_mask : snapshots with TimeStep index <= timestep_mask are discarded as start-up transient
%              (6 in create_data_structures_XvH_full.m, PoF 2024)
% Outputs, all [n_points x 1] column vectors (scattered points of the slice):
%   U, V, W  : time-averaged velocity components in X (streamwise), Y (lateral), Z (vertical) [m/s]
%   epsilon  : time-averaged turbulence dissipation rate [m^2/s^3];  k : turbulent kinetic energy [m^2/s^2]
%   nut      : time-averaged eddy viscosity nu_T [m^2/s];  p : kinematic pressure p/rho [m^2/s^2]
%   X, Y, Z  : point coordinates [m] (rotor centre at X = Y = 0; Z = 0 at H-Rotor mid-height)
% Callers (create_data_structures_XvH_full.m etc.) wrap the outputs in scatteredInterpolant objects and
% resample them on regular meshgrids for the wake metrics.
% NOTE: several older callers (create_data_structures_ALM.m, create_data_structures_H_rotor_eps_variation.m,
% create_data_structures_Ming_H.m) request 9 outputs [U,V,W,epsilon,k,p,X,Y,Z]; with the current
% 10-output signature their 'p' receives nut and X/Y/Z are shifted by one.
%% Post processing code for ALM + OpenFOAM --- X-type vs H-type
% Function to Read the csv files for H-type
function [U, V, W, epsilon, k, nut, p, X, Y, Z] = ReadALM_H(filename, D, timestep_mask)
% Read the csv files

%Test variables

% Example arguments for testing the function as a script (PoF 2024 H-Rotor, D = 122.55 m):
% filename = 'O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P0_full_new_epsilon2p5/hvawt_Re1.5e7_xL_1.csv';
% D = 122.55;
% timestep_mask = 6;


DataFloat = readmatrix(filename);  % [n_rows x n_cols] CSV contents (header row skipped); one row per sample point per snapshot

%Refinement region of mesh - region of interest
% type searchableBox;
% min (-0.45 -0.45 -0.45);
% max (3.3 0.45 0.45);   

% We need only the area of refinement for our interest, as everything else
% is not required
% Crop to |Y| < 1.5D and |Z| < 1.5D (columns 4 and 5).
refinement = find(DataFloat(:,4)> -1.5*D & DataFloat(:,4) < 1.5*D & DataFloat(:,5) > -1.5*D & DataFloat(:,5) < 1.5*D);
DataFloat = DataFloat(refinement,:);

%Reading the data
timestepRaw = DataFloat(:,1);  % column 1: ParaView TimeStep index of the snapshot [-]
timeRaw = DataFloat(:,2);  % column 2: simulation time [s]
XRaw = DataFloat(:,3);  % columns 3-5: point coordinates X (streamwise), Y (lateral, >0 windward), Z (vertical) [m]
YRaw = DataFloat(:,4);
ZRaw = DataFloat(:,5);
URaw = DataFloat(:,6);  % columns 6-8: velocity components U_x, U_y, U_z [m/s]
VRaw = DataFloat(:,7);
WRaw = DataFloat(:,8);
epsilonRaw = DataFloat(:,9);  % column 9: turbulence dissipation rate epsilon [m^2/s^3]
kRaw = DataFloat(:,13);  % column 13: turbulent kinetic energy k [m^2/s^2] (columns 10-12 skipped, presumably force.turbine x/y/z)
nutRaw = DataFloat(:,14);  % column 14: turbulent eddy viscosity nu_T [m^2/s]
pRaw = DataFloat(:,15);  % column 15: kinematic pressure p/rho [m^2/s^2] (incompressible solver)
% vorticityRaw = DataFloat(:,16);


% Masking the values
% Discard the start-up transient: keep snapshots whose ParaView TimeStep index > timestep_mask.
mask = timestepRaw > timestep_mask; %takes time-averaging only from 3rd timestep where the flow would have convected completely downwind
time = unique(timeRaw(mask));  % simulation times [s] of the retained snapshots
timestep = unique(timestepRaw(mask));  %gets the unqiue time steps from the RAW time stamps
lim_mask = timestepRaw < 1 ;  % unused
len = length(timestepRaw(lim_mask));  % unused


% Reshape each field to [n_points x n_snapshots]. Assumes every snapshot lists the same points in
% the same order (true for a fixed slice exported with WriteTimeSteps).
U_temp = reshape(URaw(mask), [], length(timestep));
V_temp = reshape(VRaw(mask), [], length(timestep));
W_temp = reshape(WRaw(mask), [], length(timestep));
epsilon_temp = reshape(epsilonRaw(mask), [], length(timestep));
k_temp = reshape(kRaw(mask), [], length(timestep));
nut_temp = reshape(nutRaw(mask), [], length(timestep));
p_temp = reshape(pRaw(mask), [], length(timestep));
% vorticity_temp = reshape(vorticityRaw(mask), [], length(timestep));
% Point coordinates [m] taken from the first snapshot -> [n_points x 1].
X = reshape(XRaw(mask), [], length(timestep));
Y = reshape(YRaw(mask), [], length(timestep));
Z = reshape(ZRaw(mask), [], length(timestep));
X = X(:,1);
Y = Y(:,1);
Z = Z(:,1);


% Midpoint value of each field between consecutive snapshots -> [n_points x (n_snapshots-1)].
U_temp = (U_temp(:,1:end-1) + U_temp(:,2:end))/2;  %Averages between consecutive time steps to reduce overshoot/undershoot in time averaging
V_temp = (V_temp(:,1:end-1) + V_temp(:,2:end))/2;
W_temp = (W_temp(:,1:end-1) + W_temp(:,2:end))/2;
epsilon_temp = (epsilon_temp(:,1:end-1) + epsilon_temp(:,2:end))/2;
k_temp = (k_temp(:,1:end-1) + k_temp(:,2:end))/2;
nut_temp = (nut_temp(:,1:end-1) + nut_temp(:,2:end))/2;
p_temp = (p_temp(:,1:end-1) + p_temp(:,2:end))/2;
% vorticity_temp = (vorticity_temp(:,1:end-1) + vorticity_temp(:,2:end))/2;

% Time-weighted (trapezoidal) average over the retained window:
%   phi_avg = sum_k 0.5*(phi_k + phi_k+1)*(t_k+1 - t_k) / (t_end - t_1)  -> [n_points x 1].
% Matrix product [n_points x (n_snap-1)] * diff(time) [(n_snap-1) x 1].
U = U_temp*diff(time)./(time(end)-time(1));
V = V_temp*diff(time)./(time(end)-time(1));
W = W_temp*diff(time)./(time(end)-time(1));
epsilon = epsilon_temp*diff(time)./(time(end)-time(1));
k = k_temp*diff(time)./(time(end)-time(1));
nut = nut_temp*diff(time)./(time(end)-time(1));
p = p_temp*diff(time)./(time(end)-time(1));
% vorticity = vorticity_temp*diff(time)./(time(end)-time(1));

% Vorticity values seem to be messy from the H-VAWT simulations. For the
% abstract, curl function in matlab will be used instead.
end

