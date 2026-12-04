% read_hrotor_blades_performance_parameters_farm.m - read blade-level angle of attack and relative velocity of
% blade 1 of one farm turbine from turbinesFoam output and keep the revolution before the final
% (usually incomplete) one, i.e. the last complete revolution.
% [alpha_curve, rel_vel_curve, azimuth_new] = read_hrotor_blades_performance_parameters_farm(path, D, U, tsr, turbine_count)
%   path          : folder with turbine<N>.blade1.csv (callers: postProcessing/actuatorLines/<start time>/)
%   D [m], U [m/s], tsr [-] : diameter, reference velocity and tip-speed ratio used to convert time to azimuth
%   turbine_count : turbine number N (1..3)
% Outputs over one revolution: alpha_curve [deg] (column 6), rel_vel_curve [m/s] (column 5), azimuth_new [deg]
% in [0, 360). Column meaning follows the turbinesFoam actuator-line output header (time, x, y, z, rel_vel_mag,
% alpha_deg, ...); the values are blade-level quantities as written by turbinesFoam (alpha_deg is Goude flow-curvature corrected, author-confirmed).
% Only referenced in commented-out code of plot_ALM_windfarm_rotor_performance.m (reviewer plots); the
% element-based calculate_hrotor_performance_parameters_farm.m is used instead.
% Not linked to a publication (only referenced in commented-out code).
function [alpha_curve, rel_vel_curve, azimuth_new] = read_hrotor_blades_performance_parameters_farm(path, D, U, tsr, turbine_count)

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

%% Read the RAW data from the turbine blade files directly
filename = sprintf(append(path,'turbine%g.blade1.csv'), turbine_count);
data = readmatrix(filename);

time = data(:,1);
rel_vel = data(:,5);  % column 5: relative velocity magnitude [m/s]
alpha_deg = data(:,6);  % column 6: angle of attack [deg]

% Azimuth from time assuming constant rotor speed omega = lambda*U/R: theta = omega*t [deg].
azimuth = time*U*tsr/(D/2)*180/pi;
revs = floor(azimuth/360);

mask_revs = revs == max(revs)-1;  % Refining mask to get the revolution before the last
azimuth = azimuth(mask_revs);
time = time(mask_revs);
revs = azimuth/360;
rev = revs - floor(revs);
azimuth_new = rev*360;  % azimuth within the revolution [deg]

alpha_curve = alpha_deg(mask_revs);
rel_vel_curve = rel_vel(mask_revs);

end