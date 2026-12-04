% calculate_available_power.m - coefficient of available power C_AP for a hypothetical downstream turbine (HDT)
% at a range of lateral offsets y_o (moving integration window).
% Implements Phys. Fluids 2024 Eq. (3) (Table III, Fig. 8-9) and JRSE 2026 Eq. (3) (Fig. 5):
%   C_AP(x0, y_o) = (1/A) int int_S (u/U_inf)^3 dy dz,
%   S = rotor frontal-area polygon (rectangle for H-Rotor, two stacked trapezoids for X-Rotor) shifted by y_o.
% Details: u is capped at U_inf before cubing (local speed-up does not raise C_AP above freestream), and any part of
% the window lying outside the sampled plane ('domain') is assumed to see freestream, i.e. adds (A - area_inside)
% with (u/U)^3 = 1.
% geom_struct = calculate_available_power(geom_struct, yq, zq, location, U, rot_y, rot_z, domain, y_window, A)
%   geom_struct : [n_loc x 3] struct array (row i = cross plane location(i), column j = pitch -10/0/+10 deg);
%                 uses .uq = time-averaged streamwise velocity on the grid [m/s]
%   yq, zq      : [nz x ny] meshgrid of Y (lateral, >0 windward) and Z (vertical) [m]
%   location    : plane positions (only the length is used)
%   U           : freestream/reference velocity U_inf [m/s]
%   rot_y, rot_z: vertices [m] of the HDT frontal-area polygon centred at y_o = 0
%                 (X-Rotor: D*[-1/6 -0.5 0.5 1/6 0.5 -0.5 -1/6], Z from the cone angles; H-Rotor: D x H rectangle)
%   domain      : polyshape of the sampled plane extent (callers: +/-1.5 D square)
%   y_window    : vector of lateral offsets y_o of the HDT centre [m] (callers: steps of 0.05 D over the plane)
%   A           : reference frontal area [m^2] used for normalisation and the outside-domain correction
%                 (12 870 m^2 for both rotors in PoF 2024)
% Output: adds .ap(k) = C_AP at offset y_window(k) [-], for each (i,j).
% Called by plotting_ALM_full_lower_pitched.m (PoF 2024) and plot_ALM_windfarm_ABL.m (JRSE 2026).
%% Function to calculate the available power for a rotor configuration

function [geom_struct] = calculate_available_power(geom_struct, yq, zq, location, U, rot_y, rot_z, domain, y_window, A)

for i = 1:length(location)
    for j = 1:3  % j = pitch case index (-10, 0, +10 deg)
        for k = 1:length(y_window)  % k = lateral offset index of the HDT
            mask = inpolygon(yq(:,:) - y_window(k), zq(:,:), rot_y, rot_z);  %This gives a mask that returns 1 if the point lies inside moving window
            U_masked = geom_struct(i,j).uq.*mask;  % To get the velocities that are only in the mask
            % Cap u at U_inf and normalise: u/U_inf in [.., 1]; zeros outside the window contribute nothing.
            U_masked(U_masked > U) = U;
            U_masked = U_masked./U;
            y = yq(1,:);  % lateral coordinate vector [m]
            z = zq(:,1);  % vertical coordinate vector [m]
            
            ap = trapz(y, trapz(z, U_masked.^3));  %All the 0 velocites would not contribute to the integration at all  % int int (u/U)^3 dy dz over the window [m^2]
            % Correction for windows extending beyond the sampled plane: the missing area (A - area inside 'domain')
            % is assumed to carry freestream, (u/U)^3 = 1. NOTE: uses A rather than the polygon area itself.
            % For the X-Rotor polygon passed by the caller (area about 12 838 m^2 < A = 12 870 m^2) this branch is therefore
            % always taken and adds about 0.0025 to C_AP, which makes a freestream window return C_AP = 1.
            check_y = (rot_y + y_window(k));  % window polygon shifted by y_o
            check_z = rot_z;
            check_polyshape = polyshape(check_y, check_z);
            check_intersection = intersect(domain, check_polyshape);
            check_area = area(check_intersection);  % part of the window inside the sampled plane [m^2]
            if check_area < A
                ap = ap + A - check_area;
            end
            geom_struct(i,j).ap(k) = ap/A;  % C_AP = (1/A) int_S (u/U)^3 dA [-]
        end
    end
end