% power_calculation_XROTOR.m - script version of calculate_power_xrotor.m for one case: full-scale X-Rotor,
% pitch 0 (X_rotor_full/Xrotor_P0, single turbine files turbine.csv / turbine.blade*.element*.csv), U = 12 m/s
% (U^2 = 144 hard-coded), lambda = 4, revolution window 740 < t <= 750 s.
% Results left in the workspace: torque [N m], cq, cp, ct [-].
% Run from ALM-OpenFOAM/Adhyanth_cases (relative paths). Not linked to a publication (exploratory / internal analysis).
% Method (as coded):
%   for each of the 18 elements of the upper blade (blade1) and the lower blade (blade3):
%     r = 25 + z*cos(60) (upper) or 25 + |z*cos(40)| (lower)  [m], z = element z coordinate (column 5)
%     fx_sum += fx*r, fy_sum += fy*r;  thrust += fx
%   f_torque = fx_sum*cos(theta) + fy_sum*sin(theta)  (theta = turbine azimuth from turbine<N>.csv column 2)
%   torque = mean(2*f_torque_lower + 2*f_torque_upper)  (factor 2 = two blade pairs)
%   C_Q = torque/(0.5*1.225*U^2*12870*75),  C_P = lambda*C_Q,  C_T = mean(2*thrust/(0.5*1.225*U^2*12870))
%   (rho = 1.225 kg/m^3, A = 12 870 m^2 and R = 75 m hard-coded = full-scale X-Rotor).
% Element columns used (turbinesFoam actuatorLineElement output): 5 z [m], 8 alpha [deg], 10 cl, 11 cd,
%   12-14 element force components fx, fy, fz in the global frame [N], 16-17 read as c_tang, c_norm (unused).
% NOTES: (1) fx_sum/fy_sum are not reset between the upper and lower loops, so f_torque_lower
%   also contains the upper-blade sums; (2) z*cos(60) = z*sin(30) and |z|*cos(40) = |z|*sin(50) equal the radial
%   offset only if z is the distance along the coned blade, whereas column 5 is a coordinate;
%   (3) only blade1/blade3 are read and multiplied by 2 instead of reading all blades.
%% Code to calculate the power of the X-Rotor

clear all

%%

z_sum = 0;  % unused accumulators below (z_sum ... c_norm_sum)
cl_sum = 0;
cd_sum = 0;
fx_sum = 0;
fy_sum = 0;
fz_sum = 0;
c_tang_sum = 0;
c_norm_sum = 0;
thrust = 0;  % sum of element fx over all elements [N]

% Rotor-level turbinesFoam output: column 1 time [s], column 2 rotor azimuth angle_deg [deg].
data = readmatrix('X_rotor_full/Xrotor_P0/postProcessing/turbines/0/turbine.csv');

time = data(:,1);
azimuth = data(:,2);

% Select the time window of (approximately) the last revolution, then re-reference the azimuth.
mask = time > 740 & time <= 750;   %Taking the last revolution - approximately
time = time(mask);
azimuth = azimuth(mask);
azimuth = azimuth - azimuth(1);  % azimuth relative to the start of the window [deg]

mask_azimuth = azimuth >= 0 & azimuth <= 360;  % Refining mask to get exact last revolution
azimuth = azimuth(mask_azimuth);
time = time(mask_azimuth);

clear data

%Upper blade calculations
% Upper blade (blade1): sum radius-weighted element forces over 18 elements.
for i = 1:18
    data = readmatrix(sprintf('X_rotor_full/Xrotor_P0/postProcessing/actuatorLineElements/0/turbine.blade1.element%g.csv', i-1));
    z = data(:,5);  % column 5: element z coordinate [m]
    cl = data(:,10);
    cd = data(:,11);
    fx = data(:,12);  % column 12: element force x component [N]
    fy = data(:,13);  % column 13: element force y component [N]
    fz = data(:,14);
    c_tang = data(:,16);
    c_norm = data(:,17);
    
    
    z = z(mask);
    cl = cl(mask);
    cd = cd(mask);
    fx = fx(mask);
    fy = fy(mask);
    fz = fz(mask);
    c_tang = c_tang(mask);
    c_norm = c_norm(mask);
    
    z = z(mask_azimuth);
    cl = cl(mask_azimuth);
    cd = cd(mask_azimuth);
    fx = fx(mask_azimuth);
    fy = fy(mask_azimuth);
    fz = fz(mask_azimuth);
    c_tang = c_tang(mask_azimuth);
    c_norm = c_norm(mask_azimuth);
    
    r = z.*cosd(60) + 25;  % radial position of the element [m] (see NOTE (2) in header)

%     z_sum = z_sum + z;
%     cl_sum = cl_sum + cl;
%     cd_sum = cd_sum + cd;
    fx_sum = fx_sum + fx.*r;  % sum of fx*r [N m]
    fy_sum = fy_sum + fy.*r;
    fz_sum = fz_sum + fz.*r;
    
    thrust = thrust + fx;  % streamwise force sum [N]
%     c_tang_sum = c_tang_sum + c_tang;
%     c_norm_sum = c_norm_sum + c_norm;
    
end

f_torque_upper = fx_sum.*cosd(azimuth) + fy_sum.*sind(azimuth); %as the radius of each blade section is multipled already

%% Lower blade caltulations
% Lower blade (blade3). NOTE: fx_sum, fy_sum and fz_sum continue from the upper-blade loop.
for i = 1:18
    data = readmatrix(sprintf('X_rotor_full/Xrotor_P0/postProcessing/actuatorLineElements/0/turbine.blade3.element%g.csv', i-1));
    z = data(:,5);
    cl = data(:,10);
    cd = data(:,11);
    fx = data(:,12);
    fy = data(:,13);
    fz = data(:,14);
    c_tang = data(:,16);
    c_norm = data(:,17);
    
    
    z = z(mask);
    cl = cl(mask);
    cd = cd(mask);
    fx = fx(mask);
    fy = fy(mask);
    fz = fz(mask);
    c_tang = c_tang(mask);
    c_norm = c_norm(mask);
    
        
    z = z(mask_azimuth);
    cl = cl(mask_azimuth);
    cd = cd(mask_azimuth);
    fx = fx(mask_azimuth);
    fy = fy(mask_azimuth);
    fz = fz(mask_azimuth);
    c_tang = c_tang(mask_azimuth);
    c_norm = c_norm(mask_azimuth);
    
    r = abs(z.*cosd(40)) + 25;  % radial position of the lower-blade element [m]

%     z_sum = z_sum + z;
%     cl_sum = cl_sum + cl;
%     cd_sum = cd_sum + cd;
    fx_sum = fx_sum + fx.*r;
    fy_sum = fy_sum + fy.*r;
    fz_sum = fz_sum + fz.*r;
    
    thrust = thrust + fx;
%     c_tang_sum = c_tang_sum + c_tang;
%     c_norm_sum = c_norm_sum + c_norm;
    
end
f_torque_lower = fx_sum.*cosd(azimuth) + fy_sum.*sind(azimuth); %as the radius of each blade section is multipled already

%%
% Rotor torque and coefficients (U = 12 m/s, lambda = 4, rho, A, R hard-coded).
torque = mean(2*f_torque_lower + 2*f_torque_upper);  %Sums the array elements as we need rotor torque
cq = torque/(0.5*1.225*144*12870*75);  % C_Q = Q/(0.5 rho U^2 A R), U^2 = 144
cp = cq*4;  %Cq times TSR is Cp  % C_P = lambda C_Q with lambda = 4
ct = 2*thrust/(0.5*1.225*144*12870);  % C_T = 2*sum(fx)/(0.5 rho U^2 A)
ct = mean(ct);
