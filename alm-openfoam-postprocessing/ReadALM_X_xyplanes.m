% ReadALM_X_xyplanes.m - read a ParaView-exported CSV of a horizontal (X-Y) slice of an X-Rotor ALM case and
% return time-averaged fields at the slice points. Variant of ReadALM_X.m with a different crop, no nut output and
% sign-flipped Y and Z coordinates.
% [U, V, W, epsilon, k, p, X, Y, Z] = ReadALM_X_xyplanes(filename, D, timestep_mask)
%   filename : CSV from ParaView with all time steps; assumed columns 1 TimeStep index, 2 Time [s], 3-5 X Y Z [m],
%              6-8 U [m/s], 9 epsilon, 13 k, 15 p (as in ReadALM_X.m)
%   D        : rotor diameter [m]; keeps points with -1.5D < Y < 1.5D and -1.5D < X < 10D
%   timestep_mask : snapshots with TimeStep index <= timestep_mask are discarded (start-up transient)
% Outputs [n_points x 1]: U, V, W time-averaged velocity [m/s]; epsilon [m^2/s^3]; k [m^2/s^2]; p kinematic
%   pressure [m^2/s^2]; X [m]; Y and Z [m] returned with reversed sign (Y = -Y_csv, Z = -Z_csv).
% Called by create_data_XROTOR_full.m and create_data_XROTOR_full_3xinline.m (files ..._zh_1.csv, i.e. a horizontal
% plane, for the WindTech 2023 conference plots).
% Y and Z are negated for plotting, i.e. to set the orientation of the figures (author-confirmed).
%% Post processing code for ALM + OpenFOAM --- X-type vs H-type
% Function to Read the csv files for X type
function [U, V, W, epsilon, k, p, X, Y, Z] = ReadALM_X_xyplanes(filename, D, timestep_mask)
% Read the csv files
% filename = 'X_rotor_small/Xrotor_P10/xrotor_Re2e4_xd_1.csv';
DataFloat = readmatrix(filename);  % [n_rows x n_cols] CSV contents (header row skipped); one row per point per snapshot

%Refinement region of mesh - region of interest
% type searchableBox;
% min (-0.45 -0.45 -0.45);
% max (3.3 0.45 0.45);   

% We need only the area of refinement for our interest, as everything else
% is not required
% Crop: keep -1.5D < Y < 1.5D (column 4) and -1.5D < X < 10D (column 3).
refinement = find(DataFloat(:,4)> -1.5*D & DataFloat(:,4) < 1.5*D & DataFloat(:,3) > -1.5*D & DataFloat(:,3) < 10*D);
DataFloat = DataFloat(refinement,:);

%Reading the data
timestepRaw = DataFloat(:,1);  % column 1: ParaView TimeStep index [-]
timeRaw = DataFloat(:,2);  % column 2: simulation time [s]
XRaw = DataFloat(:,3);  % columns 3-5: point coordinates X, Y, Z [m]
YRaw = DataFloat(:,4);
ZRaw = DataFloat(:,5);
URaw = DataFloat(:,6);  % columns 6-8: velocity components [m/s]
VRaw = DataFloat(:,7);
WRaw = DataFloat(:,8);
epsilonRaw = DataFloat(:,9);  % column 9: epsilon [m^2/s^3]
kRaw = DataFloat(:,13);  % column 13: k [m^2/s^2]
pRaw = DataFloat(:,15);  % column 15: kinematic pressure [m^2/s^2] (column 14 = nut not read)
% vorticityRaw = DataFloat(:,16);


% Masking the values 
% Discard the start-up transient: keep snapshots whose ParaView TimeStep index > timestep_mask.
mask = timestepRaw > timestep_mask;%takes time-averaging only from 3rd timestep where the flow would have convected completely downwind
time = unique(timeRaw(mask));  % simulation times [s] of the retained snapshots
timestep = unique(timestepRaw(mask));  %gets the unqiue time steps from the RAW time stamps
lim_mask = timestepRaw < 1 ;  % unused
len = length(timestepRaw(lim_mask));  % unused


% Reshape each field to [n_points x n_snapshots] (same points in the same order in every snapshot).
U_temp = reshape(URaw(mask), [], length(timestep));
V_temp = reshape(VRaw(mask), [], length(timestep));
W_temp = reshape(WRaw(mask), [], length(timestep));
epsilon_temp = reshape(epsilonRaw(mask), [], length(timestep));
k_temp = reshape(kRaw(mask), [], length(timestep));
p_temp = reshape(pRaw(mask), [], length(timestep));
% vorticity_temp = reshape(vorticityRaw(mask), [], length(timestep));
% Point coordinates [m] from the first snapshot; Y and Z sign-reversed (see header).
X = reshape(XRaw(mask), [], length(timestep));
Y = reshape(YRaw(mask), [], length(timestep));
Z = reshape(ZRaw(mask), [], length(timestep));
X = X(:,1);
Y = -Y(:,1);  % NOTE: sign reversed
Z = -Z(:,1);  % NOTE: sign reversed

% Midpoint value between consecutive snapshots -> [n_points x (n_snapshots-1)].
U_temp = (U_temp(:,1:end-1) + U_temp(:,2:end))/2;  %Averages between consecutive time steps to reduce overshoot/undershoot in time averaging
V_temp = (V_temp(:,1:end-1) + V_temp(:,2:end))/2;
W_temp = (W_temp(:,1:end-1) + W_temp(:,2:end))/2;
epsilon_temp = (epsilon_temp(:,1:end-1) + epsilon_temp(:,2:end))/2;
k_temp = (k_temp(:,1:end-1) + k_temp(:,2:end))/2;
p_temp = (p_temp(:,1:end-1) + p_temp(:,2:end))/2;
% vorticity_temp = (vorticity_temp(:,1:end-1) + vorticity_temp(:,2:end))/2;

% Time-weighted (trapezoidal) average: phi_avg = sum_k 0.5(phi_k + phi_k+1)(t_k+1 - t_k)/(t_end - t_1).
U = U_temp*diff(time)./(time(end)-time(1));
V = V_temp*diff(time)./(time(end)-time(1));
W = W_temp*diff(time)./(time(end)-time(1));
epsilon = epsilon_temp*diff(time)./(time(end)-time(1));
k = k_temp*diff(time)./(time(end)-time(1));
p = p_temp*diff(time)./(time(end)-time(1));
% vorticity = vorticity_temp*diff(time)./(time(end)-time(1));

end

