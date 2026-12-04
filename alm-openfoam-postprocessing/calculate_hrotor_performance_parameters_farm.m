% calculate_hrotor_performance_parameters_farm.m - blade-1 normal/tangential loads and mid-span angle of attack of
% one H-Rotor of the wind-farm case (JRSE 2026, reviewer plots of Fn, Ft and alpha vs azimuth) from turbinesFoam
% actuator-line ELEMENT output, recomputing Cl/Cd from the element angle of attack with the input polars.
% [Fn_limited, Ft_limited, alpha_limited, azimuth_new] = calculate_hrotor_performance_parameters_farm(path, polar_name,
%    blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch, turbine_count)
% Inputs as in calculate_hrotor_performance_parameters.m (farm values: D = 160 m, H = 160 m, c = 4 m, n = 3,
%   n_el = 100, U = 10 m/s, lambda = 4.5) plus
%   turbine_count : turbine number N in turbine<N>.blade1.element<e>.csv (1, 2, 3 = T1, T2, T3)
% Method: identical blade-element projection (see calculate_hrotor_performance_parameters.m):
%   Fn = sum_e [L cos(alpha - beta) + D sin(alpha - beta)],  Ft = sum_e [L sin(alpha - beta) - D cos(alpha - beta)],
%   theta = lambda U t / R; the revolution before the final (usually incomplete) one is kept.
% Outputs (column vectors over one revolution): Fn_limited, Ft_limited blade-1 forces [N]; alpha_limited angle of
%   attack [deg] of element floor(n_el/2)-1 (0-based, i.e. close to mid-span); azimuth_new [deg] in [0, 360).
%   C_P, C_T, C_Ty are still computed below but not returned.
% Called by plot_ALM_windfarm_rotor_performance.m.
% NOTE: as in the non-farm version, the Fn_element/Ft_element statements use 'alpha' of the last element for all
% elements (implicit expansion) instead of each element's own alpha; and flip_flag
% does not flip alpha_limited.
%% Function to evaluate the rotor performance parameters directly from the alpha and polars

function [Fn_limited, Ft_limited, alpha_limited, azimuth_new] = calculate_hrotor_performance_parameters_farm(path, polar_name, blade_span, rho, chord, D, U, tsr, n, A, n_el, flip_flag, pitch, turbine_count)



% turbine_count = 1;

% %Adhyanth H-Rotor
% polar_name = 'NACA0021_Re1p5e7';  % Adhyanth H-Rotor
% pitch = 0;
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
% Polar file given to turbinesFoam: <case>/system/<polar_name>.
polar_path = append(path, '../../../system/',polar_name);


[alpha_list, cl_list, cd_list] = read_polar_turbinesfoam(polar_path);  %Reads the input list of polars from a file

%% Calculating the cl and cd for each element in the blade to estimate blade forces
% Loop over the blade-1 elements of turbine N: re-evaluate Cl/Cd at the ALM angle of attack.
for i = 1:n_el
    % i = 1;
    filename = sprintf(append(path,'turbine%g.blade1.element%g.csv'), turbine_count, i-1);
    %Reading the data from the postProcess files of turbinesfoam
    data = readmatrix(filename);    % [n_t x n_col] element time series
    time = data(:,1);  % column 1: simulation time [s]
    root_dist = data(:,2);  % column 2: root_dist, element position along the blade (unused)
    v_rel = data(:,6);  % column 6: relative velocity magnitude [m/s]
    alpha = data(:,8);  % column 8: angle of attack alpha_deg [deg] (Goude flow-curvature corrected by turbinesFoam, author-confirmed)
    end_effect_factor = data(1,15);  % column 15: turbinesFoam end-effect factor, first time step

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
    area = blade_span/n_el * chord;  % element planform area (H/n_el)*c [m^2]
    lift(:,i) = 0.5*rho*area.*v_rel.^2.*cl_corrected(:,i);  % element lift [N]
    drag(:,i) = 0.5*rho*area.*v_rel.^2.*cd_corrected(:,i);  % element drag [N]

    %Storing mid-span alpha
    if i == floor(n_el/2)
        alpha_new = alpha;  % angle of attack time series of element floor(n_el/2)-1 [deg]
    end
end

%% Obtaining Fn and Ft for the blade
%Finding the Fn and Ft contribution of each blade element
% Element normal and tangential forces [N], [n_t x n_el]: phi = alpha - pitch (turbinesFoam default sign convention);
% Fn = L cos(phi) + D sin(phi), Ft = L sin(phi) - D cos(phi) (positive = driving).
Fn_element = lift.*cosd(alpha-pitch) + drag.*sind(alpha-pitch);
Ft_element = lift.*sind(alpha-pitch) - drag.*cosd(alpha-pitch);


%Integrating the Fn and Ft along the span
Fn = sum(Fn_element, 2);  % blade normal force [N]
Ft = sum(Ft_element, 2);  % blade tangential force [N]


% Azimuth from time at constant rotor speed omega = lambda U / R: theta = omega t [deg].
azimuth = time*U*tsr/(D/2)*180/pi;
revs = floor(azimuth/360);

mask_revs = revs == max(revs)-1;  % Refining mask to get the revolution before the last
azimuth = azimuth(mask_revs);
time = time(mask_revs);
revs = azimuth/360;
rev = revs - floor(revs);
azimuth_new = rev*360;  % azimuth within the revolution [deg]

Fn_limited = Fn(mask_revs);
Ft_limited = Ft(mask_revs);
alpha_limited = alpha_new(mask_revs);  % angle of attack near mid-span over that revolution [deg]

if flip_flag    %To flip the forces if 270 degrees is starting point of blade1
    Fn_limited = flip(Fn_limited);
    Ft_limited = flip(Ft_limited);
end

%% Plotting
% close all
% load colour
% 
% % figure(1)
% % plot(azimuth_new, Fn_limited/(0.5*rho*U^2*A));
% % xlim([0, 360])
% % 
% % xticks([0:90:360])
% % 
% % figure(2)
% % plot(azimuth_new, Ft_limited/(0.5*rho*U^2*A));
% % xlim([0, 360])
% % 
% % xticks([0:90:360])
% 
% 
% Rotor coefficients (computed but not returned): C_Q = n Ft R/(0.5 rho U^2 A R), C_P = lambda C_Q, C_Tx, C_Ty.
torque_coeff = n*Ft_limited*(D/2)/(0.5*rho*U^2*A*D/2);  %Accounts for the contribution by all blades through 'n'

power_coeff = torque_coeff*tsr;

thrust_coeff = n*(Fn_limited.*sind(azimuth_new) - Ft_limited.*cosd(azimuth_new))/(0.5*rho*U^2*A);

lat_thrust_coeff = n*(Fn_limited.*cosd(azimuth_new) + Ft_limited.*sind(azimuth_new))/(0.5*rho*U^2*A);

mean_cp = mean(power_coeff)*ones(length(azimuth_new));
mean_ct = mean(thrust_coeff)*ones(length(azimuth_new));
% 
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
