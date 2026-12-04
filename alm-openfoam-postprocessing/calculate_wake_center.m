% calculate_wake_center.m - conventional 'centre of mass' wake-centre deflection on cross-stream (Y-Z) planes.
% Implements Phys. Fluids 2024 Appendix B, Eq. (B1) (Fig. 15), and the same formula is JRSE 2026 Eq. (2) (Fig. 4):
%   y_c(X) = int int y dU dy dz / int int dU dy dz,   z_c(X) = int int z dU dy dz / int int dU dy dz,
%   with velocity deficit dU = U_inf - u (negative deficits, i.e. local speed-up, are set to 0).
% Integrals are discrete trapezoidal integrals over the whole interpolated plane.
% geom_struct = calculate_wake_center(geom_struct, yq, zq, location, U)
%   geom_struct : [n_loc x 3] struct array; row i = cross plane location(i), column j = pitch case
%                 (j = 1,2,3 -> beta = -10, 0, +10 deg in all callers). Needs field .uq = time-averaged
%                 streamwise velocity on the (yq, zq) grid [m/s].
%   yq, zq      : [nz x ny] meshgrid of lateral Y and vertical Z coordinates [m] (rotor centre at Y = 0;
%                 Z = 0 at rotor mid-height/X-Rotor root in Phys. Fluids 2024, Z = 0 at the ground in the farm case)
%   location    : vector of plane positions (X/L in Phys. Fluids 2024, X/D in the farm study); only its length
%                 and whether an entry equals 0 are used
%   U           : freestream/reference velocity U_inf [m/s] (12 m/s PoF 2024, 10 m/s JRSE 2026)
% Output: geom_struct with added fields .wake_center_y and .wake_center_z [m] (absolute, not relative to X=0;
%         both branches of the if-statements below are identical). Callers divide by D.
% Called by plotting_ALM_full_lower_pitched.m and plot_ALM_windfarm_ABL.m.
% See calculate_wake_center_approach1.m for the |y|, |z| 'wake displacement' variant (PoF 2024 Eq. 2).
%% Function to calculate wake center for VAWTs

function [geom_struct] = calculate_wake_center(geom_struct, yq, zq, location, U)

for i = 1:length(location)  %Corresponds to X/D = 0 to 10
    for j = 1:3  % j = pitch case index (-10, 0, +10 deg)
       
        % Next comment is a legacy label; the function is used for both rotors.
        %X-ROTOR - lower blades pitched
        % Velocity deficit dU = U_inf - u [m/s]; clip negative values (speed-up regions) to zero.
        U_delta = U - geom_struct(i,j).uq;
        U_delta(U_delta < 0) = 0;

        %Lateral deflection
        num = trapz(yq(1,:), trapz(zq(:,1), yq.*U_delta));  %Performs the integration in the numerator      
        den = trapz(yq(1,:), trapz(zq(:,1), U_delta));       %Performs the integration in the denominator
        if location(i) == 0
            %Gives the wake center at X/D = 0. This is used to find
            %relative wake deflection at other downstream planes
            geom_struct(i,j).wake_center_y = num/den;         
        else
            %Accurate wake center deflection relative to X/D = 0.
            geom_struct(i,j).wake_center_y = num/den;  
        end

        %Vertical deflection
        num = trapz(yq(1,:), trapz(zq(:,1), zq.*U_delta));
        den = trapz(yq(1,:), trapz(zq(:,1), U_delta));
        if location(i) == 0
            %Gives the wake center at X/D = 0. This is used to find
            %relative wake deflection at other downstream planes 
            geom_struct(i,j).wake_center_z = num/den;         
        else
            %Accurate wake center deflection relative to X/D = 0.
            geom_struct(i,j).wake_center_z = num/den;  
        end
    end
end

% To make the X/D = 0 deflection to be 0.
% geom_struct(1,1).wake_center_y = 0;
% geom_struct(1,2).wake_center_y = 0;
% geom_struct(1,3).wake_center_y = 0;
% geom_struct(1,1).wake_center_z = 0;
% geom_struct(1,2).wake_center_z = 0;
% geom_struct(1,3).wake_center_z = 0;

end