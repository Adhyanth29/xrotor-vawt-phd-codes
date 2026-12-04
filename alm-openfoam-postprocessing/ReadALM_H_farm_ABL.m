% ReadALM_H_farm_ABL.m - read one ParaView-exported CSV slice of the H-Rotor wind-farm ALM case with atmospheric
% boundary-layer inflow (JRSE 2026: three inline H-Rotors at 5D, cyclic sides at 3D, log-law inlet, U_ref = 10 m/s
% at 110 m hub height) and return time-averaged fields at the slice points.
% [U, V, W, UMean, VMean, WMean, UPrime2MeanXX, UPrime2MeanYY, UPrime2MeanZZ, UPrime2MeanXY, UPrime2MeanYZ,
%  UPrime2MeanXZ, epsilon, k, nut, p, pMean, pPrime2Mean, X, Y, Z] = ReadALM_H_farm_ABL(filename, D, timestep_mask)
% Inputs:
%   filename : CSV exported from ParaView (all time steps, AddTimeStep/AddTime) of one slice of the farm case;
%              assumed column layout is documented at the column reads below
%   D        : rotor diameter [m] (160 m, Huang 8 MW H-Rotor) used for the crop
%   timestep_mask : snapshots with TimeStep index <= timestep_mask are discarded (start-up transient)
% Outputs, all [n_points x 1] column vectors at the scattered slice points, time-averaged as below:
%   U, V, W        : time-averaged velocity components (X streamwise, Y lateral, Z vertical) [m/s]
%   UMean, VMean, WMean : time average of OpenFOAM's fieldAverage running mean [m/s]
%   UPrime2MeanXX, YY, ZZ, XY, YZ, XZ : resolved Reynolds-stress components <u_i'u_j'> [m^2/s^2]
%   epsilon [m^2/s^3], k [m^2/s^2], nut [m^2/s], p, pMean, pPrime2Mean (kinematic pressure [m^2/s^2] and its
%   mean/variance)
%   X, Y, Z        : point coordinates [m]
% Called by create_data_structures_ALM_wind_farm_H_rotor_ABL.m (cross planes xD_0..20, lateral planes yD_+/-0.5, vertical planes; timestep_mask = 7).
% Columns 19-27 are not read (correct as read, author-confirmed); they presumably hold force.turbine1..3.
%% Post processing code for ALM + OpenFOAM --- H_farm
% Function to Read the csv files for H-type
function [U, V, W, UMean, VMean, WMean, UPrime2MeanXX, UPrime2MeanYY, UPrime2MeanZZ, ...
    UPrime2MeanXY, UPrime2MeanYZ, UPrime2MeanXZ,epsilon, k, nut, p, pMean, pPrime2Mean, X, Y, Z]...
    = ReadALM_H_farm_ABL(filename, D, timestep_mask)
% Read the csv files

%Test variables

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
% Crop: keep -1.5D < Y < 1.5D and 0 < Z < 2.5D (Z measured from the ground) (columns 4 and 5).
refinement = find(DataFloat(:,4)> -1.5*D & DataFloat(:,4) < 1.5*D & DataFloat(:,5) > 0*D & DataFloat(:,5) < 2.5*D);
DataFloat = DataFloat(refinement,:);

%Reading the data
timestepRaw = DataFloat(:,1);  % column 1: ParaView TimeStep index of the snapshot [-]
timeRaw = DataFloat(:,2);  % column 2: simulation time [s]
XRaw = DataFloat(:,3);  % columns 3-5: point coordinates X (streamwise), Y (lateral, >0 windward), Z (vertical) [m]
YRaw = DataFloat(:,4);
ZRaw = DataFloat(:,5);
URaw = DataFloat(:,6);  % columns 6-8: velocity U_x, U_y, U_z at the snapshot [m/s]
VRaw = DataFloat(:,7);
WRaw = DataFloat(:,8);
UMeanRaw = DataFloat(:,9);  % columns 9-11: OpenFOAM fieldAverage running mean UMean [m/s]
VMeanRaw = DataFloat(:,10);
WMeanRaw = DataFloat(:,11);
UPrime2MeanXX = DataFloat(:,12);  % columns 12-17: UPrime2Mean <u_i'u_j'> [m^2/s^2] in the VTK/ParaView symmetric-tensor order XX, YY, ZZ, XY, YZ, XZ of the variable names - correct as read (author-confirmed; OpenFOAM's own storage order is XX, XY, XZ, YY, YZ, ZZ)
UPrime2MeanYY = DataFloat(:,13);
UPrime2MeanZZ = DataFloat(:,14);
UPrime2MeanXY = DataFloat(:,15);
UPrime2MeanYZ = DataFloat(:,16);
UPrime2MeanXZ = DataFloat(:,17);
epsilonRaw = DataFloat(:,18);  % column 18: turbulence dissipation rate epsilon [m^2/s^3]
kRaw = DataFloat(:,28);  % column 28: turbulent kinetic energy k [m^2/s^2] (columns 19-27 skipped - correct as read, author-confirmed; presumably the three force.turbine<N> vector fields, since ParaView writes the arrays in ASCII-alphabetical order Points, U, UMean, UPrime2Mean, epsilon, force.*, k, nut, p, pMean, pPrime2Mean; pMean and pPrime2Mean would then be columns 31 and 32)
nutRaw = DataFloat(:,29);  % column 29: eddy viscosity nu_T [m^2/s]
pRaw = DataFloat(:,30);  % column 30: kinematic pressure p [m^2/s^2]
pMeanRaw = DataFloat(:,30);  % NOTE: also column 30, so pMean equals p here
pPrime2MeanRaw = DataFloat(:,30);  % NOTE: also column 30, so pPrime2Mean equals p here
% vorticityRaw = DataFloat(:,16);


% Masking the values
% Discard the start-up transient: keep snapshots whose ParaView TimeStep index > timestep_mask.
mask = timestepRaw > timestep_mask; %takes time-averaging only from 3rd timestep where the flow would have convected completely downwind
time = unique(timeRaw(mask));  % simulation times [s] of the retained snapshots
timestep = unique(timestepRaw(mask));  %gets the unqiue time steps from the RAW time stamps
lim_mask = timestepRaw < 1 ;  % unused
len = length(timestepRaw(lim_mask));  % unused


% Reshape each field to [n_points x n_snapshots]. Assumes every snapshot lists the same points in
% the same order (fixed slice exported with all time steps).
U_temp = reshape(URaw(mask), [], length(timestep));
V_temp = reshape(VRaw(mask), [], length(timestep));
W_temp = reshape(WRaw(mask), [], length(timestep));
UMean_temp = reshape(UMeanRaw(mask), [], length(timestep));
VMean_temp = reshape(VMeanRaw(mask), [], length(timestep));
WMean_temp = reshape(WMeanRaw(mask), [], length(timestep));
UPrime2MeanXX_temp = reshape(UPrime2MeanXX(mask), [], length(timestep));
UPrime2MeanYY_temp = reshape(UPrime2MeanYY(mask), [], length(timestep));
UPrime2MeanZZ_temp = reshape(UPrime2MeanZZ(mask), [], length(timestep));
UPrime2MeanXY_temp = reshape(UPrime2MeanXY(mask), [], length(timestep));
UPrime2MeanYZ_temp = reshape(UPrime2MeanYZ(mask), [], length(timestep));
UPrime2MeanXZ_temp = reshape(UPrime2MeanXZ(mask), [], length(timestep));
epsilon_temp = reshape(epsilonRaw(mask), [], length(timestep));
k_temp = reshape(kRaw(mask), [], length(timestep));
nut_temp = reshape(nutRaw(mask), [], length(timestep));
p_temp = reshape(pRaw(mask), [], length(timestep));
pMean_temp = reshape(pMeanRaw(mask), [], length(timestep));
pPrime2Mean_temp = reshape(pPrime2MeanRaw(mask), [], length(timestep));
% vorticity_temp = reshape(vorticityRaw(mask), [], length(timestep));
% Point coordinates [m] taken from the first snapshot -> [n_points x 1].
X = reshape(XRaw(mask), [], length(timestep));
Y = reshape(YRaw(mask), [], length(timestep));
Z = reshape(ZRaw(mask), [], length(timestep));
X = X(:,1);
Y = Y(:,1);
Z = Z(:,1);


% Midpoint value between consecutive snapshots -> [n_points x (n_snapshots-1)].
U_temp = (U_temp(:,1:end-1) + U_temp(:,2:end))/2;  %Averages between consecutive time steps to reduce overshoot/undershoot in time averaging
V_temp = (V_temp(:,1:end-1) + V_temp(:,2:end))/2;
W_temp = (W_temp(:,1:end-1) + W_temp(:,2:end))/2;
UMean_temp = (UMean_temp(:,1:end-1) + UMean_temp(:,2:end))/2;  %Averages between consecutive time steps to reduce overshoot/undershoot in time averaging
VMean_temp = (VMean_temp(:,1:end-1) + VMean_temp(:,2:end))/2;
WMean_temp = (WMean_temp(:,1:end-1) + WMean_temp(:,2:end))/2;
UPrime2MeanXX_temp = (UPrime2MeanXX_temp(:,1:end-1) + UPrime2MeanXX_temp(:,2:end))/2;  %Averages between consecutive time steps to reduce overshoot/undershoot in time averaging
UPrime2MeanYY_temp = (UPrime2MeanYY_temp(:,1:end-1) + UPrime2MeanYY_temp(:,2:end))/2;
UPrime2MeanZZ_temp = (UPrime2MeanZZ_temp(:,1:end-1) + UPrime2MeanZZ_temp(:,2:end))/2;
UPrime2MeanXY_temp = (UPrime2MeanXY_temp(:,1:end-1) + UPrime2MeanXY_temp(:,2:end))/2;  %Averages between consecutive time steps to reduce overshoot/undershoot in time averaging
UPrime2MeanYZ_temp = (UPrime2MeanYZ_temp(:,1:end-1) + UPrime2MeanYZ_temp(:,2:end))/2;
UPrime2MeanXZ_temp = (UPrime2MeanXZ_temp(:,1:end-1) + UPrime2MeanXZ_temp(:,2:end))/2;
epsilon_temp = (epsilon_temp(:,1:end-1) + epsilon_temp(:,2:end))/2;
k_temp = (k_temp(:,1:end-1) + k_temp(:,2:end))/2;
nut_temp = (nut_temp(:,1:end-1) + nut_temp(:,2:end))/2;
p_temp = (p_temp(:,1:end-1) + p_temp(:,2:end))/2;
pMean_temp = (pMean_temp(:,1:end-1) + pMean_temp(:,2:end))/2;
pPrime2Mean_temp = (pPrime2Mean_temp(:,1:end-1) + pPrime2Mean_temp(:,2:end))/2;
% vorticity_temp = (vorticity_temp(:,1:end-1) + vorticity_temp(:,2:end))/2;

% Time-weighted (trapezoidal) average over the retained window:
%   phi_avg = sum_k 0.5*(phi_k + phi_k+1)*(t_k+1 - t_k) / (t_end - t_1)  -> [n_points x 1].
% U,V,W become time-averaged velocities; UMean etc. are time averages of OpenFOAM's running means.
U = U_temp*diff(time)./(time(end)-time(1));
V = V_temp*diff(time)./(time(end)-time(1));
W = W_temp*diff(time)./(time(end)-time(1));
UMean = UMean_temp*diff(time)./(time(end)-time(1));
VMean = VMean_temp*diff(time)./(time(end)-time(1));
WMean = WMean_temp*diff(time)./(time(end)-time(1));
UPrime2MeanXX = UPrime2MeanXX_temp*diff(time)./(time(end)-time(1));
UPrime2MeanYY = UPrime2MeanYY_temp*diff(time)./(time(end)-time(1));
UPrime2MeanZZ = UPrime2MeanZZ_temp*diff(time)./(time(end)-time(1));
UPrime2MeanXY = UPrime2MeanXY_temp*diff(time)./(time(end)-time(1));
UPrime2MeanYZ = UPrime2MeanYZ_temp*diff(time)./(time(end)-time(1));
UPrime2MeanXZ = UPrime2MeanXZ_temp*diff(time)./(time(end)-time(1));
epsilon = epsilon_temp*diff(time)./(time(end)-time(1));
k = k_temp*diff(time)./(time(end)-time(1));
nut = nut_temp*diff(time)./(time(end)-time(1));
p = p_temp*diff(time)./(time(end)-time(1));
pMean = pMean_temp*diff(time)./(time(end)-time(1));
pPrime2Mean = pPrime2Mean_temp*diff(time)./(time(end)-time(1));
% vorticity = vorticity_temp*diff(time)./(time(end)-time(1));

% Vorticity values seem to be messy from the H-VAWT simulations. For the
% abstract, curl function in matlab will be used instead.
end

