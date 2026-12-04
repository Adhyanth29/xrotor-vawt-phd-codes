% calculate_flux_Reynolds_stresses_farm.m - line-integrated turbulent (Reynolds-stress) flux of streamwise mean
% kinetic energy through the control surfaces S1-S4 of the wind-farm case (JRSE 2026 Sec. III D, turbulent part
% of Eq. (5), Fig. 8):
%   Q_turb(X) = int u * <u'u_n'> ds / (U_ref^3 * L_i),  <u'u_n'> = <u'v'> (UPrime2Mean XY) on lateral surfaces
%   S1/S3, <u'w'> (UPrime2Mean XZ) on vertical surfaces S2/S4. UPrime2Mean = OpenFOAM fieldAverage resolved
%   Reynolds-stress tensor of the URANS solution [m^2/s^2].
%   NOTE: UPrime2Mean only contains the RESOLVED (time-varying URANS) fluctuations. The modelled k-epsilon part
%   of the Reynolds stress, -nu_T (du_i/dx_j + du_j/dx_i) + (2/3) k delta_ij, is not added here, so this is the
%   resolved share of the turbulent MKE flux only. The component order of UPrime2Mean (XY, XZ) relies on the
%   column assignment in ReadALM_H_farm_ABL.m (correct as read, author-confirmed).
% geom_struct = calculate_flux_Reynolds_stresses_farm(geom_struct, xq, yq, U, AR, D, max, min, type)
%   geom_struct : [2 x 3] struct array (row = surface: lateral 1 = S1, 2 = S3; vertical 1 = S2, 2 = S4;
%                 column = pitch -10/0/+10 deg). Uses .uq [m/s], .uqPrime2MeanXY, .uqPrime2MeanXZ [m^2/s^2].
%   xq, yq, U, AR, D, max, min, type : as in calculate_flux_kinetic_energy_farm.m (yq = transverse coordinate
%                 [m], integration along its first dimension; max/min normalised by D)
% Output: adds .re_flux [1 x n_x] normalised line-integrated turbulent flux as a function of X [-].
% Called by plot_ALM_windfarm_ABL.m.
% NOTE: same masking caveat as calculate_flux_kinetic_energy_farm.m (coordinates zeroed instead of removed,
% yq overwritten inside the loop); see the consequences listed there. The published JRSE 2026 Fig. 8 was produced
% with this function as stored (author-confirmed), so the caveat applies to it.
%%Function to evaluate the flux of Reynolds stresses

function [geom_struct] = calculate_flux_Reynolds_stresses_farm(geom_struct, xq, yq, U, AR, D, max, min, type)

%% Line integral of KE of Reynolds stresses

for i = 1:2
    for j = 1:3  % j = pitch case index (-10, 0, +10 deg); i = surface index
        %Perform the line integration at each downstream location
        geom_struct(i,j).re_flux = zeros(length(xq(1,:)));  % preallocation (overwritten below)
        if type == "lateral"                 %Flag to check which velocity components to use based on integration plane
                dir_vel = geom_struct(i,j).uq;  % advecting streamwise velocity u [m/s]
                Re = geom_struct(i,j).uqPrime2MeanXY;  % <u'v'> Reynolds shear stress [m^2/s^2]
                % Re = geom_struct(i,j).kq;
                len = D*AR;  % lateral surface length = H [m]
        elseif type == "vertical"
                dir_vel = geom_struct(i,j).uq;  % advecting streamwise velocity u [m/s]
                Re = geom_struct(i,j).uqPrime2MeanXZ;  % <u'w'> Reynolds shear stress [m^2/s^2]
                % Re = geom_struct(i,j).kq;
                len = D;  % vertical surface length = D [m]
        end
        mask = (yq >=min*D & yq<=max*D);  % true inside the transverse extent of the surface
        Re = Re.*mask;   %This removes all the velocity values outside of the integration surface range
        yq = yq.*mask;
        
        dir_vel = dir_vel.*mask;
        % Integrand u * <u'u_n'> [m^3/s^3]; integrated over the transverse coordinate -> [m^4/s^3].
        integrand = Re .* dir_vel;        %Forms the integrand
        integral = trapz(yq(:,1), integrand);    %Integrate along the perpendicular plane to streamwise
        
        geom_struct(i,j).re_flux = integral./(U^3*len); %Normalise the integration  % normalise by U_ref^3 * L_i (JRSE 2026 Fig. 8)
    end
end