% calculate_wake_center_approach2.m - exploratory wake-centre variant: separate centre-of-mass positions of the
% wake deficit in the positive and negative half-planes (Y>0 windward / Y<0 leeward; Z>0 / Z<0), each expressed
% relative to the value at the location(i) == 0 plane (assumed to be the first row of geom_struct).
%   y_c,P = int int_{y>=0} y dU dy dz / int int_{y>=0} dU dy dz  (likewise y_c,N, z_c,P, z_c,N), dU = U_inf - u >= 0.
% Not used in the published figures (the paper uses approach1, PoF 2024 Eq. 2, and the conventional method,
% Appendix B). No caller found in this folder.
% geom_struct = calculate_wake_center_approach2(geom_struct, yq, zq, location, U)
%   geom_struct : [n_loc x 3] struct array (row = plane location, column = pitch case -10/0/+10 deg), field .uq [m/s]
%   yq, zq      : [nz x ny] meshgrid of Y and Z [m];  location : plane positions;  U : U_inf [m/s]
% Output fields: .wake_center_y_approach2_P/_N, .wake_center_z_approach2_P/_N [m]; also sets
%   .wake_center_y_approach2 and .wake_center_z_approach2 of row 1 to 0 (these fields are not computed elsewhere here).
% Half-plane trick: coordinates of the excluded half are set to 0, so in trapz those segments have zero width and
% drop out of the integral.
%% Function to calculate wake center for VAWTs

function [geom_struct] = calculate_wake_center_approach2(geom_struct, yq, zq, location, U)

% To separate the domain y and z into positive and negative values
yq_P = yq.*(yq>=0);   %Gives a domain with only positive values laterally
yq_N = yq.*(yq<=0);   %Gives a domain with only negative values laterally

zq_P = zq.*(zq>=0);   %Gives a domain with only positive values axially
zq_N = zq.*(zq<=0);   %Gives a domain with only negative values axially

for i = 1:length(location)  %Corresponds to X/D = 0 to 10
    for j = 1:3  % j = pitch case index (-10, 0, +10 deg)
       
        %To get the velocity defecit, and eliminate velocity that is
        %negative (to remove numerical approximations that occured in the
        %flowfield
        U_delta = U - geom_struct(i,j).uq;
        U_delta(U_delta < 0) = 0;

        %Lateral deflection calculation - positive half
        num = trapz(yq_P(1,:), trapz(zq(:,1), yq_P.*U_delta));  %Performs the integration in the numerator      
        den = trapz(yq_P(1,:), trapz(zq(:,1), U_delta));       %Performs the integration in the denominator
        if location(i) == 0
            %Gives the wake center at X/D = 0. This is used to find
            %relative wake deflection at other downstream planes
            geom_struct(i,j).wake_center_y_approach2_P = num/den;         
        else
            %Accurate wake center deflection relative to X/D = 0.
            % Relative to the first-row (X = 0) plane value computed above for the same pitch case.
            geom_struct(i,j).wake_center_y_approach2_P = num/den - geom_struct(1,j).wake_center_y_approach2_P;  
        end

        %Lateral deflection calculation - negative half
        num = trapz(yq_N(1,:), trapz(zq(:,1), yq_N.*U_delta));  %Performs the integration in the numerator      
        den = trapz(yq_N(1,:), trapz(zq(:,1), U_delta));       %Performs the integration in the denominator
        if location(i) == 0
            %Gives the wake center at X/D = 0. This is used to find
            %relative wake deflection at other downstream planes
            geom_struct(i,j).wake_center_y_approach2_N = num/den;         
        else
            %Accurate wake center deflection relative to X/D = 0.
            geom_struct(i,j).wake_center_y_approach2_N = num/den - geom_struct(1,j).wake_center_y_approach2_N;  
        end


        %Vertical deflection calculation - positive half
        num = trapz(yq(1,:), trapz(zq_P(:,1), zq_P.*U_delta));  %Performs the integration in the numerator      
        den = trapz(yq(1,:), trapz(zq_P(:,1), U_delta));       %Performs the integration in the denominator
        if location(i) == 0
            %Gives the wake center at X/D = 0. This is used to find
            %relative wake deflection at other downstream planes
            geom_struct(i,j).wake_center_z_approach2_P = num/den;         
        else
            %Accurate wake center deflection relative to X/D = 0.
            geom_struct(i,j).wake_center_z_approach2_P = num/den - geom_struct(1,j).wake_center_z_approach2_P;  
        end

        %Vertical deflection calculation - negative half
        num = trapz(yq(1,:), trapz(zq_N(:,1), zq_N.*U_delta));  %Performs the integration in the numerator      
        den = trapz(yq(1,:), trapz(zq_N(:,1), U_delta));       %Performs the integration in the denominator
        if location(i) == 0
            %Gives the wake center at X/D = 0. This is used to find
            %relative wake deflection at other downstream planes
            geom_struct(i,j).wake_center_z_approach2_N = num/den;         
        else
            %Accurate wake center deflection relative to X/D = 0.
            geom_struct(i,j).wake_center_z_approach2_N = num/den - geom_struct(1,j).wake_center_z_approach2_N;  
        end
    end
end

% To make the X/D = 0 deflection to be 0.
geom_struct(1,1).wake_center_y_approach2 = 0;
geom_struct(1,2).wake_center_y_approach2 = 0;
geom_struct(1,3).wake_center_y_approach2 = 0;
geom_struct(1,1).wake_center_z_approach2 = 0;
geom_struct(1,2).wake_center_z_approach2 = 0;
geom_struct(1,3).wake_center_z_approach2 = 0;

end