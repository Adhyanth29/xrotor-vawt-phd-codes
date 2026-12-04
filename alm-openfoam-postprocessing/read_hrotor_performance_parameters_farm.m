% read_hrotor_performance_parameters_farm.m - read the rotor-level performance time series written by turbinesFoam
% for one turbine of the wind-farm case and keep the revolution before the final (usually incomplete) one, i.e. the last complete revolution.
% [power_curve, thrust_coeff, torque_coeff, azimuth_new] = read_hrotor_performance_parameters_farm(path, D, U, tsr, turbine_count)
%   path          : folder postProcessing/turbines/<start time>/ of the case (ends with '/')
%   D             : rotor diameter [m] (160);  U : reference velocity [m/s] (10);  tsr : tip-speed ratio lambda [-] (4.5)
%   turbine_count : turbine number N in the file name turbine<N>.csv (1, 2, 3 = T1, T2, T3)
% Assumed turbinesFoam column layout of turbine<N>.csv: time, angle_deg, tsr, cp, cd (drag = streamwise thrust
% coefficient), ct (torque coefficient); coefficients use the reference area/velocity set in the turbinesFoam
% dictionary.
% Outputs (column vectors over one revolution):
%   power_curve  : C_P(theta) [-] (column 4);  thrust_coeff : C_T(theta) [-] (column 5);
%   torque_coeff : C_Q(theta) [-] (column 6);  azimuth_new : azimuth theta in [0, 360) [deg]
% Used by plot_ALM_windfarm_rotor_performance.m (JRSE 2026 Fig. 9: mean C_P, C_T per turbine and farm power
% density).
function [power_curve, thrust_coeff, torque_coeff, azimuth_new] = read_hrotor_performance_parameters_farm(path, D, U, tsr, turbine_count)

%% Test variables
% turbine_count = 1;
% 
% % %Adhyanth H-Rotor
% D = 160;
% AR = 1;
% H = AR*D;
% A = H*D;
% L = sqrt(A);
% U = 10;
% tsr = 4.5; 
% 
% chord = 4;
% 
% path = sprintf('O:/ALM-OpenFOAM/Windfarm cases/Improved_H_rotor_3xinf_5Dx3D_pitch%g_ABL/postProcessing/turbines/300.033/', pitch);

%% Read the RAW data from the turbine files directly
filename = sprintf(append(path,'turbine%g.csv'), turbine_count);
data = readmatrix(filename);

time = data(:,1);
power = data(:,4);  % column 4: power coefficient C_P [-]
thrust = data(:,5);  % column 5: streamwise force (thrust) coefficient [-]
torque = data(:,6);  % column 6: torque coefficient C_Q [-]

% Azimuth from time assuming constant rotor speed omega = lambda*U/R: theta = omega*t [deg] (theta = 0 at t = 0).
azimuth = time*U*tsr/(D/2)*180/pi;
revs = floor(azimuth/360);  % number of completed revolutions

mask_revs = revs == max(revs)-1;  % Refining mask to get the revolution before the last
azimuth = azimuth(mask_revs);
time = time(mask_revs);
revs = azimuth/360;  % revolution count as a real number
rev = revs - floor(revs);  % fraction of the current revolution
azimuth_new = rev*360;  % azimuth within the revolution [deg]

power_curve = power(mask_revs);
thrust_coeff = thrust(mask_revs);
torque_coeff = torque(mask_revs);

end