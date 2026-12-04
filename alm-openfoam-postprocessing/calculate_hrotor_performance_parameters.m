% calculate_hrotor_performance_parameters.m - rotor loads and performance of an H-Rotor from turbinesFoam
% actuator-line ELEMENT output, recomputing Cl/Cd from the element angle of attack with the input polars.
% Called for the PoF 2024 H-Rotor cases (D = 122.55 m, c = 4.61 m): plot_ALM_CACTUS_rotor_performance.m writes
% sensitivity_hrotor.eps into that paper's figure folder (Appendix A, Fig. 13); plotting_ALM_full_lower_pitched.m uses
% it for the normal-load polar and the mean C_Tx/C_Ty (matching PoF 2024 Fig. 4 / Table II by content; the stored
% script saves normal_load_polar into the thesis figure folder).
% [power_coeff, thrust_coeff, lat_thrust_coeff, Fn_limited, Ft_limited, azimuth_new] =
%    calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch)
% Inputs:
%   path       : postProcessing/actuatorLineElements/<start time>/ folder of the case (ends with '/'); the polar is
%                read from <path>/../../../system/<polar_name>
%   polar_name : turbinesFoam polar file name, e.g. 'NACA0021_Re1p5e7'
%   blade_span : blade length H [m] (AR*D);  rho : air density [kg/m^3] (1.225);  chord : blade chord c [m]
%   D          : rotor diameter [m];  U : freestream velocity U_inf [m/s];  tsr : tip-speed ratio lambda [-]
%   n          : number of blades;  A : reference (frontal) area [m^2] used in the coefficients
%   n_el       : number of actuator-line elements per blade (files turbine.blade1.element0..n_el-1.csv)
%   flip_flag  : if true, reverse the force series (comment: when blade 1 starts at 270 deg)
%   pitch      : blade pitch offset beta [deg] (positive = leading edge towards the rotation axis)
% Element file columns (turbinesFoam actuatorLineElement output): 1 time [s], 2 root_dist, 6 rel_vel_mag
%   [m/s], 8 alpha_deg [deg], 15 end_effect_factor [-] (other columns not used).
% Method (blade element, per element e and time step):
%   Cl, Cd = polar(alpha);  Cl is multiplied by the turbinesFoam end-effect factor (first time step value)
%   L = 0.5 rho (H/n_el * c) V_rel^2 Cl,  D_e = 0.5 rho (H/n_el * c) V_rel^2 Cd
%   phi = alpha - beta (flow angle relative to the blade tangent as used in the code)
%   Fn = sum_e [L cos(phi) + D_e sin(phi)],  Ft = sum_e [L sin(phi) - D_e cos(phi)]   (per blade, [N])
%   theta = omega t = lambda U t / R  [deg]; only the revolution before the final (usually
%   incomplete) one is kept, i.e. the last complete revolution
%   C_Q = n Ft R / (0.5 rho U^2 A R),  C_P = lambda C_Q,
%   C_Tx = n (Fn sin(theta) - Ft cos(theta)) / (0.5 rho U^2 A)  (streamwise),
%   C_Ty = n (Fn cos(theta) + Ft sin(theta)) / (0.5 rho U^2 A)  (lateral)
%   (n times the blade-1 value at the same azimuth: instantaneous values are not phase-summed over the blades,
%   but their revolution means equal the rotor means.)
% Outputs (column vectors over one revolution): power_coeff C_P(theta), thrust_coeff C_Tx(theta),
%   lat_thrust_coeff C_Ty(theta) [-]; Fn_limited, Ft_limited blade-1 normal/tangential force [N];
%   azimuth_new theta in [0, 360) [deg].
% Called by plotting_ALM_full_lower_pitched.m and plot_ALM_CACTUS_rotor_performance.m.
% NOTE: the Fn_element/Ft_element statements use 'alpha' from the last loop iteration (the last element) for all elements via implicit
% expansion, instead of each element's own alpha. NOTE: the function calls 'close all' and loads colour.mat (needs it on the path).
%% Function to evaluate the rotor performance parameters directly from the alpha and polars

function [power_coeff, thrust_coeff, lat_thrust_coeff, Fn_limited, Ft_limited, azimuth_new] = calculate_hrotor_performance_parameters(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch)



turbine_count = 1;  % unused here (kept from the farm version)

% %Adhyanth H-Rotor
% polar_name = 'NACA0021_Re1p5e7';  % Adhyanth H-Rotor
% pitch = 0;
% path = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/H_rotor_full/P%g_full_new/postProcessing/actuatorLineElements/0/', pitch);  % Adhyanth H-Rotor
% blade_span = 52.5*2;
% rho = 1.225;
% chord = 4.61;
% U = 12;
% tsr = 4;
% D = 61.275*2;
% A = blade_span*D;
% n = 2;
% n_el = 30;
% flip_flag = 0;

%% Reading the polars that are input to turbinesFoam
%Assigning path to read the input polars given to the system.
% Polar file given to turbinesFoam: <case>/system/<polar_name> (path is three levels below the case folder).
polar_path = append(path, '../../../system/',polar_name);


[alpha_list, cl_list, cd_list] = read_polar_turbinesfoam(polar_path);  %Reads the input list of polars from a file

%% Calculating the cl and cd for each element in the blade to estimate blade forces
% Loop over the blade-1 elements: re-evaluate Cl/Cd at the ALM angle of attack and form element lift/drag.
for i = 1:n_el
    % i = 1;
    filename = sprintf(append(path,'turbine.blade1.element%g.csv'), i-1);
    %Reading the data from the postProcess files of turbinesfoam
    data = readmatrix(filename);    % [n_t x n_col] element time series
    time = data(:,1);  % column 1: simulation time [s]
    root_dist = data(:,2);  % column 2: root_dist, position of the element along the blade (unused)
    v_rel = data(:,6);  % column 6: relative velocity magnitude at the element [m/s]
    alpha = data(:,8);  % column 8: angle of attack [deg]
    end_effect_factor = data(1,15);  % column 15: turbinesFoam end-effect (tip-loss) factor, first time step

    % My own interpolation of Cl and Cd
    
    %Interpolates and finds Cl and Cd corresponding to the alpha value output
    %from turbinesfoam
    for j = 1:length(alpha)
        cl(j) = interpolate_Cl_Cd(alpha_list, cl_list, alpha(j));
        cd(j) = interpolate_Cl_Cd(alpha_list, cd_list, alpha(j));
    end


    cl_corrected(:,i) = cl'*end_effect_factor;  %This accounts for the end effects on the lift
    cd_corrected(:,i) = cd';    %no corrrection, but to keep the name consistent

    % Finding Fn, Ft
    area = blade_span/n_el * chord;  % element planform area dA = (H/n_el) * c [m^2]
    lift(:,i) = 0.5*rho*area.*v_rel.^2.*cl_corrected(:,i);  % element lift [N]
    drag(:,i) = 0.5*rho*area.*v_rel.^2.*cd_corrected(:,i);  % element drag [N]
end

%% Obtaining Fn and Ft for the blade
%Finding the Fn and Ft contribution of each blade element
% Element normal and tangential forces [N], [n_t x n_el]: phi = alpha - pitch (turbinesFoam default sign convention);
% Fn = L cos(phi) + D sin(phi), Ft = L sin(phi) - D cos(phi) (positive = driving).
Fn_element = lift.*cosd(alpha-pitch) + drag.*sind(alpha-pitch);
Ft_element = lift.*sind(alpha-pitch) - drag.*cosd(alpha-pitch);


%Integrating the Fn and Ft along the span
Fn = sum(Fn_element, 2);  % blade normal force [N] (sum over elements)
Ft = sum(Ft_element, 2);  % blade tangential force [N]

% Azimuth from time at constant rotor speed omega = lambda U / R: theta = omega t [deg] (theta = 0 at t = 0).
azimuth = time*U*tsr/(D/2)*180/pi;
revs = floor(azimuth/360);  % number of completed revolutions

mask_revs = revs == max(revs)-1;  % Refining mask to get the revolution before the last
azimuth = azimuth(mask_revs);
time = time(mask_revs);
revs = azimuth/360;
rev = revs - floor(revs);
azimuth_new = rev*360;  % azimuth within the revolution [deg]

Fn_limited = Fn(mask_revs);  % blade-1 normal force over that revolution [N]
Ft_limited = Ft(mask_revs);  % blade-1 tangential force over that revolution [N]

if flip_flag    %To flip the forces if 270 degrees is starting point of blade1
    Fn_limited = flip(Fn_limited);
    Ft_limited = flip(Ft_limited);
end

%% Plotting
close all
load colour

% figure(1)
% plot(azimuth_new, Fn_limited/(0.5*rho*U^2*A));
% xlim([0, 360])
% 
% xticks([0:90:360])
% 
% figure(2)
% plot(azimuth_new, Ft_limited/(0.5*rho*U^2*A));
% xlim([0, 360])
% 
% xticks([0:90:360])


% Rotor coefficients (n identical blades): C_Q = n Ft R/(0.5 rho U^2 A R); C_P = lambda C_Q;
% C_Tx (streamwise) and C_Ty (lateral) from projecting Fn, Ft with the azimuth (quantities of PoF 2024 Table II).
torque_coeff = n*Ft_limited*(D/2)/(0.5*rho*U^2*A*D/2);  %Accounts for the contribution by all blades through 'n'

power_coeff = torque_coeff*tsr;  % C_P = lambda * C_Q

thrust_coeff = n*(Fn_limited.*sind(azimuth_new) - Ft_limited.*cosd(azimuth_new))/(0.5*rho*U^2*A);  % streamwise thrust coefficient C_Tx(theta)

lat_thrust_coeff = n*(Fn_limited.*cosd(azimuth_new) + Ft_limited.*sind(azimuth_new))/(0.5*rho*U^2*A);  % lateral thrust coefficient C_Ty(theta)

mean_cp = mean(power_coeff)*ones(length(azimuth_new));  % for the commented-out plots
mean_ct = mean(thrust_coeff)*ones(length(azimuth_new));

% figure(3)
% txt1 = {sprintf('$C_p$ = %g', mean(power_coeff))};
% txt2 = {sprintf('$C_t$ = %g', mean(thrust_coeff))};
% title(sprintf('Pitch = %g', pitch))
% yyaxis left
% hold on
% plot(azimuth_new, power_coeff, 'DisplayName', '')
% plot(azimuth_new, mean_cp, '--', 'LineWidth', 0.5, 'MarkerSize', 0.001)
% ylabel('$C_p$', 'Interpreter','latex')
% text(200, mean(power_coeff) + 0.075, 0, txt1, 'FontSize', 12, 'interpreter', 'latex', 'color', colour.pastel_blue);
% 
% yyaxis right
% plot(azimuth_new, thrust_coeff, 'DisplayName', '')
% plot(azimuth_new, mean_ct, '--', 'LineWidth', 0.5, 'MarkerSize', 0.001)
% xlim([0, 360])
% ylabel('$C_t$', 'Interpreter','latex')
% xlabel('$\theta$', 'Interpreter','latex')
% 
% text(200, mean(thrust_coeff) + 0.12, 0, txt2, 'FontSize', 12, 'interpreter', 'latex', 'color', colour.red);
% 
% xlim([0, 360])
% xticks([0:90:360])

end
