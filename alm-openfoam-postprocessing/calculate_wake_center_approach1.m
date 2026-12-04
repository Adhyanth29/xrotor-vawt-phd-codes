% calculate_wake_center_approach1.m - 'wake displacement' using absolute coordinates (modified centre of mass).
% Implements Phys. Fluids 2024 Sec. III C, Eq. (2) (Fig. 7):
%   y_c(X) = int int |y| dU dy dz / int int dU dy dz,   z_c(X) = int int |z| dU dy dz / int int dU dy dz,
%   dU = U_inf - u (negative deficits clipped to 0). Using |y| and |z| prevents windward/leeward (upper/lower)
%   wake parts from cancelling, so the result is the mean shift of the wake away from the rotor centre lines.
% geom_struct = calculate_wake_center_approach1(geom_struct, yq, zq, location, U)
%   geom_struct : [n_loc x 3] struct array; row i = cross plane location(i) (X/L = 0..10 in PoF 2024),
%                 column j = pitch case (-10, 0, +10 deg). Uses field .uq = time-averaged u on the grid [m/s].
%   yq, zq      : [nz x ny] meshgrid of lateral Y and vertical Z [m], rotor centred at Y = Z = 0
%                 (X-Rotor: Z = 0 at the blade root/cross-beam; H-Rotor: Z = 0 at mid-height)
%   location    : vector of plane positions (only its length and zero entries are used)
%   U           : freestream velocity U_inf [m/s]
% Output: adds .wake_center_y_approach1 and .wake_center_z_approach1 [m] (callers divide by D).
% Called by plotting_ALM_full_lower_pitched.m ('Wake shift using |y| and |z| approach' figure).
%% Function to calculate wake center for VAWTs

function [geom_struct] = calculate_wake_center_approach1(geom_struct, yq, zq, location, U)

for i = 1:length(location)  %Corresponds to X/D = 0 to 10
    for j = 1:3  % j = pitch case index (-10, 0, +10 deg)
       
        % Next comment is a legacy label; the function is used for both rotors.
        %X-ROTOR - lower blades pitched
        % Velocity deficit dU = U_inf - u [m/s]; clip negative values (speed-up regions) to zero.
        U_delta = U - geom_struct(i,j).uq;
        U_delta(U_delta < 0) = 0;

        %Lateral deflection
        num = trapz(yq(1,:), trapz(zq(:,1), abs(yq).*U_delta));  %Performs the integration in the numerator      
        den = trapz(yq(1,:), trapz(zq(:,1), U_delta));       %Performs the integration in the denominator
        if location(i) == 0
            %Gives the wake center at X/D = 0. This is used to find
            %relative wake deflection at other downstream planes
            geom_struct(i,j).wake_center_y_approach1 = num/den;         
        else
            %Accurate wake center deflection relative to X/D = 0.
            geom_struct(i,j).wake_center_y_approach1 = num/den;  
        end

        %Vertical deflection
        num = trapz(yq(1,:), trapz(zq(:,1), abs(zq).*U_delta));
        den = trapz(yq(1,:), trapz(zq(:,1), U_delta));
        if location(i) == 0
            %Gives the wake center at X/D = 0. This is used to find
            %relative wake deflection at other downstream planes
            geom_struct(i,j).wake_center_z_approach1 = num/den;         
        else
            %Accurate wake center deflection relative to X/D = 0.
            geom_struct(i,j).wake_center_z_approach1 = num/den;  
        end
    end
end

% % To make the X/D = 0 deflection to be 0.
% geom_struct(1,1).wake_center_y_approach1 = 0;
% geom_struct(1,2).wake_center_y_approach1 = 0;
% geom_struct(1,3).wake_center_y_approach1 = 0;
% geom_struct(1,1).wake_center_z_approach1 = 0;
% geom_struct(1,2).wake_center_z_approach1 = 0;
% geom_struct(1,3).wake_center_z_approach1 = 0;

end