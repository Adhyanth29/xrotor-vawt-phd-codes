% calculate_xrotor_performance_parameters.m - rotor loads and performance of the X-Rotor from turbinesFoam actuator-
% line ELEMENT output (coned upper and lower blades), recomputing Cl/Cd from the element angle of attack with the
% spanwise-varying input polars. Called for the PoF 2024 X-Rotor cases:
% plot_ALM_CACTUS_rotor_performance.m writes sensitivity_xrotor.eps into that paper's figure folder (Appendix A,
% Fig. 14) and plotting_ALM_full_lower_pitched.m uses it for the normal-load polar and mean C_Tx/C_Ty (matching
% PoF 2024 Fig. 4 / Table II by content; saved into the thesis figure folder in the stored script). Also called for
% the lab-scale X-Rotor ALM (plot_ALM_lab_scale_rotor_performance.m; part of the PhD thesis, lab-scale ALM validation, author-confirmed).
% [power_coeff, thrust_coeff, lat_thrust_coeff, Fn_limited_rotor, Ft_limited_rotor, azimuth_new, alpha_store] =
%    calculate_xrotor_performance_parameters(path, polar_name, blade_span_upper, blade_span_lower, height_upper,
%    height_lower, rho, chord_upper, chord_lower, D, U, tsr, n, A, n_el, flip_flag, pitch)
% Inputs:
%   path        : postProcessing/actuatorLineElements/<start time>/ folder (ends with '/'); polars are read from
%                 <path>/../../../system/
%   polar_name  : [n_el x 16] char array of polar file names ordered thin -> thick ('NACA0008_Re1p5e7' ...
%                 'NACA0025_Re1p5e7'); row i is used for lower-blade element i (tip -> root) and row n_el-i+1 for
%                 upper-blade element i (root -> tip), i.e. NACA0025 at the root, NACA0008 at the tips
%   blade_span_upper, blade_span_lower : blade lengths [m] (100, 65 full scale)
%   height_upper : [1 x n_el] vertical distance of the upper-blade elements above the root [m] (0 .. 86.6, root -> tip)
%   height_lower : [1 x n_el] vertical distance of the lower-blade elements below the root [m] (42.1 .. 0, tip -> root)
%   rho [kg/m^3]; chord_upper, chord_lower : [1 x n_el] element chords [m] in the same element order
%                 (upper 10 -> 5 m root -> tip, lower 7 -> 14 m tip -> root)
%   D : tip diameter [m] (150);  U : U_inf [m/s];  tsr : lambda at the tip [-];  n : number of blade pairs (2)
%   A : frontal area [m^2] (12 870);  n_el : elements per blade (18);  flip_flag : reverse series if true;
%   pitch : blade pitch offset beta [deg]
% Files: upper blade = turbine.blade1.element<e>.csv, lower blade = turbine.blade3.element<e>.csv; the two are
%   combined at the same azimuth, i.e. blade 3 is treated as the lower blade on blade 1's arm.
%   Columns used (turbinesFoam): 1 time [s], 6 rel_vel_mag [m/s], 8 alpha_deg [deg], 15 end_effect_factor.
% Method, per blade (cone angle gamma = 30 deg upper, 50 deg lower; root radius 25 m):
%   Cl,Cd = polar_i(alpha) (Cl times end-effect factor);  L, D_e = 0.5 rho (span/n_el * c_i) V_rel^2 (Cl, Cd)
%   Fn = sum_e [L cos(alpha-beta) + D_e sin(alpha-beta)],  Ft = sum_e [L sin(alpha-beta) - D_e cos(alpha-beta)]
%   element radius r_e = 25 + h_e tan(gamma);  torque Q = sum_e Ft_e r_e
%   streamwise thrust  T_x = n [Fn cos(gamma) sin(theta) - Ft cos(theta)]  (Fn cos(gamma) = horizontal part of Fn)
%   lateral thrust     T_y = n [Fn cos(gamma) cos(theta) + Ft sin(theta)]
%   C_Q = n (Q_upper + Q_lower)/(0.5 rho U^2 A R), R = D/2;  C_P = lambda C_Q;
%   C_Tx = (T_x,upper + T_x,lower)/(0.5 rho U^2 A);  C_Ty likewise;  theta = lambda U t / R;
%   the revolution before the final (usually incomplete) one is kept (n times the blade-pair value at the same
%   azimuth, not phase-summed).
% Outputs (over one revolution): power_coeff, thrust_coeff (C_Tx), lat_thrust_coeff (C_Ty) [-];
%   Fn_limited_rotor, Ft_limited_rotor = upper + lower blade normal/tangential force of one blade pair [N]
%   (not cone-projected); azimuth_new [deg] in [0, 360); alpha_store = [n_t x 2*n_el] angle of attack [deg],
%   lower-blade elements first, then upper-blade elements.
% NOTE: the Fn_element_lower/Ft_element_lower and Fn_element_upper/Ft_element_upper statements use 'alpha' of the
% last element of each loop for all elements (implicit
% expansion) instead of the element-wise values kept in alpha_store_lower/_upper; Fn_element_lower_limited and
% Ft_element_lower_limited index a matrix with a logical vector (unused results).
% NOTE: chord_*/height_* are given at 18 stations from root to tip inclusive (spacing span/17), whereas the element
% area uses span/n_el; radius and chord are thus station values, not exactly the turbinesFoam element-centre values.
%% Function to evaluate the rotor performance parameters directly from the alpha and polars

function [power_coeff, thrust_coeff, lat_thrust_coeff, Fn_limited_rotor, Ft_limited_rotor, azimuth_new, alpha_store] = calculate_xrotor_performance_parameters(path, polar_name, blade_span_upper, blade_span_lower, height_upper, height_lower, rho, chord_upper, chord_lower, D, U, tsr, n, A, n_el, flip_flag, pitch)

% %X-Rotor Test variables
% polar_name = ['NACA0008_Re1p5e7'; 'NACA0009_Re1p5e7'; 'NACA0010_Re1p5e7'; ...
%     'NACA0011_Re1p5e7'; 'NACA0012_Re1p5e7'; 'NACA0013_Re1p5e7'; ...
%     'NACA0014_Re1p5e7'; 'NACA0015_Re1p5e7'; 'NACA0016_Re1p5e7'; ...
%     'NACA0017_Re1p5e7'; 'NACA0018_Re1p5e7'; 'NACA0019_Re1p5e7'; ...
%     'NACA0020_Re1p5e7'; 'NACA0021_Re1p5e7'; 'NACA0022_Re1p5e7'; ...
%     'NACA0023_Re1p5e7'; 'NACA0024_Re1p5e7'; 'NACA0025_Re1p5e7'];
% 
% pitch = 0;
% 
% path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon3_turb_refined/postProcessing/actuatorLineElements/0/', pitch, pitch);
% turbine_count = 1;
% blade_span_upper = 100;
% blade_span_lower = 65;
% rho = 1.225;
% chord_upper = [10 9.71 9.41 9.12 8.82 8.53 8.24 7.94 7.65 7.35 7.06 6.76 6.47 6.18 5.88 5.59 5.29 5];
% chord_lower = [7 7.41 7.82 8.24 8.65 9.06 9.47 9.88 10.29 10.71 11.12 11.53 11.94 12.35 12.76 13.18 13.59 14];
% 
% height_lower = [42.1 39.62 37.15 34.67 32.19 29.72 27.24 24.76 22.29 19.81 17.34 14.86 12.38 9.91 7.43 4.95 2.48 0];
% height_upper = [0 5.09 10.19 15.28 20.38 25.47 30.56 35.66 40.75 45.85 50.94 56.04 61.13 66.22 71.32 76.41 81.51 86.6];
% 
% U = 12;
% tsr = 4;
% D = 150;
% A = 12870;
% n_el = 18;
% flip_flag = 0;

%% Reading the polars that are input to turbinesFoam -  Lower blades
%Assigning path to read the input polars given to the system.
% Lower blade (turbine.blade3): loop over elements, element 1 = tip (thinnest polar, chord 7 m) to n_el = root.
for i = 1:n_el
    polar_path = append(path, '../../../system/',polar_name(i,:));  % polar of the i-th thinnest section

    % Calculating the cl and cd for each element in both the blades to estimate blade forces

    [alpha_list, cl_list, cd_list] = read_polar_turbinesfoam(polar_path);  %Reads the input list of polars from a file


    % Calculating the cl and cd for each element in the lower blade to estimate blade forces
    
    filename = sprintf(append(path,'turbine.blade3.element%g.csv'), i-1);
    %Reading the data from the postProcess files of turbinesfoam
    data = readmatrix(filename);  
    time = data(:,1);  % column 1: simulation time [s]
    root_dist = data(:,2);  % column 2: root_dist (unused)
    v_rel = data(:,6);  % column 6: relative velocity magnitude [m/s]
    alpha = data(:,8);  % column 8: angle of attack [deg]
    end_effect_factor = data(1,15);  % column 15: turbinesFoam end-effect factor (first time step)
    
    %Interpolates and finds Cl and Cd corresponding to the alpha value output
    %from turbinesfoam
    for j = 1:length(alpha)
        cl(j) = interpolate_Cl_Cd(alpha_list, cl_list, alpha(j));
        cd(j) = interpolate_Cl_Cd(alpha_list, cd_list, alpha(j));
    end
    
    
    cl_corrected(:,i) = cl'*end_effect_factor;  %This accounts for the end effects on the lift
    % cl_corrected(:,i) = cl';  %No tip-correction
    cd_corrected(:,i) = cd';    %no corrrection, but to keep the name consistent

    % Finding Fn, Ft
    area = blade_span_lower/n_el * chord_lower(i);  % element planform area [m^2]
    lift(:,i) = 0.5*rho*area.*v_rel.^2.*cl_corrected(:,i);  % element lift [N]
    drag(:,i) = 0.5*rho*area.*v_rel.^2.*cd_corrected(:,i);  % element drag [N]
    alpha_store_lower(:,i) = alpha;  % [n_t x n_el] angle of attack history
end

%% Obtaining Fn and Ft for lower blade
%Finding the Fn and Ft contribution of each blade element
% Element normal/tangential forces [N], [n_t x n_el], with phi = alpha - pitch (turbinesFoam default sign convention).
Fn_element_lower = lift.*cosd(alpha-pitch) + drag.*sind(alpha-pitch);
Ft_element_lower = lift.*sind(alpha-pitch) - drag.*cosd(alpha-pitch);

%Calculating torque, before integrating the span
% Element radius from the cone angle of the lower blade (50 deg from vertical) and 25 m root radius [m].
radius_lower = tand(50)*height_lower + 25;
torque_lower_el = Ft_element_lower.*radius_lower;  % element torque contribution Ft_e * r_e [N m]

%Integrating the Fn and Ft along the span
Fn_lower = sum(Fn_element_lower, 2);  % lower-blade normal force [N]
Ft_lower = sum(Ft_element_lower, 2);  % lower-blade tangential force [N]
torque_lower_temp = sum(torque_lower_el, 2);  % lower-blade torque [N m]

% Azimuth from time at constant rotor speed omega = lambda U / R: theta = omega t [deg].
azimuth = time*U*tsr/(D/2)*180/pi;
revs = floor(azimuth/360);

mask_revs = revs == max(revs)-1;  % Refining mask to get the revolution before the last
azimuth = azimuth(mask_revs);
time = time(mask_revs);
revs = azimuth/360;
rev = revs - floor(revs);
azimuth_new = rev*360;  % azimuth within the revolution [deg]

Fn_limited_lower = Fn_lower(mask_revs);
Ft_limited_lower = Ft_lower(mask_revs);

Fn_element_lower_limited = Fn_element_lower(mask_revs);  % unused
Ft_element_lower_limited = Ft_element_lower(mask_revs);  % unused
torque_lower = torque_lower_temp(mask_revs);


alpha_masked_lower = alpha_store_lower(mask_revs, :);

if flip_flag == 1   %To flip the forces if 270 degrees is starting point of blade1
    Fn_limited_lower = flip(Fn_limited_lower);
    Ft_limited_lower = flip(Ft_limited_lower);
    torque_lower = flip(torque_lower);
end
%% Calculating torque, thrust

% Lower-blade streamwise and lateral force of n blades [N]; cos(50) projects Fn on the horizontal plane.
thrust_lower = n*(Fn_limited_lower.*sind(azimuth_new)*cosd(50) - Ft_limited_lower.*cosd(azimuth_new));

lat_thrust_lower = n*(Fn_limited_lower.*cosd(azimuth_new)*cosd(50) + Ft_limited_lower.*sind(azimuth_new));

% mean_cp = mean(power_coeff)*ones(length(azimuth_new));
% mean_ct = mean(thrust_coeff)*ones(length(azimuth_new));


%% %% Reading the polars that are input to turbinesFoam -  Upper blades
% Upper blade (turbine.blade1): element 1 = root (NACA0025, chord 10 m) to n_el = tip (NACA0008, 5 m).
for i = 1:n_el
    polar_path = append(path, '../../../system/',polar_name(end - i + 1,:));  % polar of the i-th thickest section (root first)

    
    [alpha_list, cl_list, cd_list] = read_polar_turbinesfoam(polar_path);  %Reads the input list of polars from a file

    filename_upper = sprintf(append(path,'turbine.blade1.element%g.csv'), i-1);
    %Reading the data from the postProcess files of turbinesfoam
    data = readmatrix(filename_upper);  
    time = data(:,1);  % column 1: simulation time [s]
    root_dist = data(:,2);
    v_rel = data(:,6);  % column 6: relative velocity [m/s]
    alpha = data(:,8);  % column 8: angle of attack [deg]
    end_effect_factor = data(1,15);  % column 15: end-effect factor
    
    %Interpolates and finds Cl and Cd corresponding to the alpha value output
    %from turbinesfoam
    for j = 1:length(alpha)
        cl_upper(j) = interpolate_Cl_Cd(alpha_list, cl_list, alpha(j));
        cd_upper(j) = interpolate_Cl_Cd(alpha_list, cd_list, alpha(j));
    end
    
    
    % cl_corrected_upper(:,i) = cl_upper';  %No tip-correction
    cl_corrected_upper(:,i) = cl_upper'*end_effect_factor;  %This accounts for the end effects on the lift
    cd_corrected_upper(:,i) = cd_upper';    %no corrrection, but to keep the name consistent

    % Finding Fn, Ft
    area = blade_span_upper/n_el * chord_upper(i);  % element planform area [m^2]
    lift_upper(:,i) = 0.5*rho*area.*v_rel.^2.*cl_corrected_upper(:,i);
    drag_upper(:,i) = 0.5*rho*area.*v_rel.^2.*cd_corrected_upper(:,i);

    alpha_store_upper(:,i) = alpha;
end

%% Obtaining Fn and Ft for the upper blade
%Finding the Fn and Ft contribution of each blade element

% Element normal/tangential forces [N] for the upper blade, phi = alpha - pitch (turbinesFoam default sign convention).
Fn_element_upper = lift_upper.*cosd(alpha-pitch) + drag_upper.*sind(alpha-pitch);
Ft_element_upper = lift_upper.*sind(alpha-pitch) - drag_upper.*cosd(alpha-pitch);

%Calcualting torque, before integrating the span
% Element radius from the cone angle of the upper blade (30 deg from vertical) and 25 m root radius [m].
radius_upper = tand(30)*height_upper + 25;
torque_upper_el = Ft_element_upper.*radius_upper;  % element torque Ft_e * r_e [N m]

%Integrating the Fn and Ft along the span

Fn_upper = sum(Fn_element_upper, 2);  % upper-blade normal force [N]
Ft_upper = sum(Ft_element_upper, 2);  % upper-blade tangential force [N]
torque_upper_temp = sum(torque_upper_el, 2);  % upper-blade torque [N m]


azimuth = time*U*tsr/(D/2)*180/pi;
revs = floor(azimuth/360);

mask_revs = revs == max(revs)-1;  % Refining mask to get the revolution before the last
azimuth = azimuth(mask_revs);
time = time(mask_revs);
revs = azimuth/360;
rev = revs - floor(revs);
azimuth_new = rev*360;

Fn_limited_upper = Fn_upper(mask_revs);
Ft_limited_upper = Ft_upper(mask_revs);
torque_upper = torque_upper_temp(mask_revs);

alpha_masked_upper = alpha_store_upper(mask_revs,:);

if flip_flag == 1   %To flip the forces if 270 degrees is starting point of blade1
    Fn_limited_upper = flip(Fn_limited_upper);
    Ft_limited_upper = flip(Ft_limited_upper);
    torque_upper = flip(torque_upper);
end

%% Calculate torque, power, and thrust
% %TORQUE method 2:
% torque_upper = Ft_limited_upper*D/2;
% torque_lower = Ft_limited_lower*D/2;

% Upper-blade streamwise and lateral force of n blades [N]; cos(30) projects Fn on the horizontal plane.
thrust_upper = n*(Fn_limited_upper.*sind(azimuth_new)*cosd(30) - Ft_limited_upper.*cosd(azimuth_new));

lat_thrust_upper = n*(Fn_limited_upper.*cosd(azimuth_new)*cosd(30) + Ft_limited_upper.*sind(azimuth_new));

Fn_limited_rotor = (Fn_limited_upper + Fn_limited_lower);  % normal force of one upper + lower blade pair [N]
Ft_limited_rotor = (Ft_limited_upper + Ft_limited_lower);  % tangential force of one blade pair [N]

% Rotor coefficients: C_Q = n (Q_up + Q_low)/(0.5 rho U^2 A R), C_P = lambda C_Q,
% C_Tx, C_Ty = (T_up + T_low)/(0.5 rho U^2 A) (quantities of PoF 2024 Table II).
torque_coeff = n*(torque_upper + torque_lower)/(0.5*rho*U^2*A*D/2);
power_coeff = torque_coeff*tsr;  % C_P = lambda * C_Q

thrust_coeff = (thrust_lower + thrust_upper)/(0.5*rho*U^2*A);  % streamwise thrust coefficient C_Tx(theta)
lat_thrust_coeff = (lat_thrust_lower + lat_thrust_upper)/(0.5*rho*U^2*A);  % lateral thrust coefficient C_Ty(theta)

alpha_store = [alpha_masked_lower, alpha_masked_upper];  % [n_t x 2*n_el]: lower elements then upper elements [deg]

%% Plotting

% load colour
% 
% figure(1)
% plot(azimuth, (Fn_limited_upper + Fn_limited_lower)/(0.5*rho*U^2*12870));
% 
% 
% figure(2)
% plot(azimuth, (Ft_limited_upper + Ft_limited_lower)/(0.5*rho*U^2*12870));
% 
% 
% figure(3)
% txt1 = {sprintf('$C_p$ = %g', mean(power_coeff))};
% txt2 = {sprintf('$C_t$ = %g', mean(thrust_coeff))};
% title(sprintf('Pitch = %g', pitch))
% yyaxis left
% hold on
% plot(azimuth, power_coeff, 'DisplayName', '')
% plot(azimuth, mean(power_coeff).*ones(length(azimuth)))
% ylabel('$C_p$', 'Interpreter','latex')
% text(200, mean(power_coeff) + 0.075, 0, txt1, 'FontSize', 12, 'interpreter', 'latex', 'color', colour.pastel_blue);
% 
% yyaxis right
% plot(azimuth, thrust_coeff, 'DisplayName', '')
% plot(azimuth, mean(thrust_coeff).*ones(length(azimuth)))
% xlim([0, 360])
% ylabel('$C_t$', 'Interpreter','latex')
% xlabel('$\theta$', 'Interpreter','latex')
% 
% text(200, mean(thrust_coeff) + 0.12, 0, txt2, 'FontSize', 12, 'interpreter', 'latex', 'color', colour.red);

% varargout = [power_coeff, thrust_coeff, Fn_limited, Ft_limited];
end
