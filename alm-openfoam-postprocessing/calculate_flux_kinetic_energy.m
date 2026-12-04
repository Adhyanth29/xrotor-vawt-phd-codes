% calculate_flux_kinetic_energy.m - line-integrated advective flux of mean kinetic energy through the control
% surfaces S1-S4 around the wake (Phys. Fluids 2024 Sec. III F, Eqs. (6)-(7), Figs. 11-12).
%   K = 0.5 (u^2 + v^2 + w^2)  (mean kinetic energy per unit mass, time-averaged velocities)
%   Q(X) = int K * u_n ds / (U_inf^3 * L_i),  u_n = v on lateral surfaces (S1 at Y = -D/2, S3 at Y = +D/2),
%          u_n = w on vertical surfaces (S2 below, S4 above the rotor); ds along the transverse in-plane direction.
%   The sign convention 'entering = positive' is applied by the caller (S3/S4 results are negated when plotted).
% geom_struct = calculate_flux_kinetic_energy(geom_struct, xq, yq, U, AR, D, max, min, type)
%   geom_struct : [2 x 3] struct array; row i = surface (lateral: 1 = S1 Y=-D/2, 2 = S3 Y=+D/2;
%                 vertical: 1 = S2 lower, 2 = S4 upper), column j = pitch -10/0/+10 deg.
%                 Uses .uq, .vq, .wq = time-averaged velocity components on the (xq, yq) grid [m/s].
%   xq    : [n_t x n_x] meshgrid of streamwise X [m] (only its size is used)
%   yq    : [n_t x n_x] meshgrid of the transverse in-plane coordinate [m] (Z for lateral X-Z planes,
%           Y for vertical X-Y planes); integration is along its first dimension, column yq(:,1)
%   U     : freestream velocity U_inf [m/s]
%   AR    : rotor aspect ratio H/D [-] (0.857); lateral surface length L_i = D*AR = H
%   D     : rotor diameter [m]; vertical surface length L_i = D
%   max, min : transverse limits of the surface, normalised by D (shadow the MATLAB builtins inside this function;
%           only used by the commented-out masking lines)
%   type  : "lateral" (S1/S3, X-Z planes) or "vertical" (S2/S4, X-Y planes)
% Output: adds .ke_flux = [1 x n_x] normalised line-integrated flux as a function of X [-].
% Called by plotting_ALM_full_lower_pitched.m. Farm version: calculate_flux_kinetic_energy_farm.m.
% NOTE: the statement 'dir_vel = dir_vel.*mask' uses 'mask', whose definition is in the commented-out masking
% lines above it; as stored, the function therefore stops with an undefined-variable error unless those lines
% are re-enabled. If they are re-enabled exactly as written (including 'yq = yq.*mask'), the end-point caveat
% described in calculate_flux_kinetic_energy_farm.m applies here too; without any mask the integral runs over the
% whole transverse extent of the grid while still being normalised by L_i. Run note: the KE-flux section of
% plotting_ALM_full_lower_pitched.m needs the mask lines of this function active.
%%Function to evaluate the flux of mean kinetic energy

function [geom_struct] = calculate_flux_kinetic_energy(geom_struct, xq, yq, U, AR, D, max, min, type)

%% Line integral of mean kinetic energy

for i = 1:2
    for j = 1:3  % j = pitch case index (-10, 0, +10 deg); i = surface index
        %Perform the line integration at each downstream location
        geom_struct(i,j).ke_flux = zeros(length(xq(1,:)));  % preallocation (overwritten below)
        % Twice the mean kinetic energy, u^2 + v^2 + w^2 [m^2/s^2] (factor 0.5 applied at the integration).
        uq = geom_struct(i,j).uq.^2 + geom_struct(i,j).vq.^2 + geom_struct(i,j).wq.^2;
        % mask = (yq >=min*D & yq<=max*D);
        % uq = uq.*mask;   %This removes all the velocity values outside of the integration surface range
        % yq = yq.*mask;
        if type == "lateral"                 %Flag to check which velocity components to use based on integration plane
                dir_vel = geom_struct(i,j).vq;
                len = D*AR;  % length of the lateral surface = rotor height H [m]
        elseif type == "vertical"
                dir_vel = geom_struct(i,j).wq;
                len = D;  % length of the vertical surface = D [m]
        end
        dir_vel = dir_vel.*mask;
        integrand = uq .* dir_vel;        %Forms the integrand
        integral = 0.5*trapz(yq(:,1), integrand);    %Integrate along the perpendicular plane to streamwise
        
        geom_struct(i,j).ke_flux = integral./(U^3*len); %Normalise the integration  % normalise by U_inf^3 * L_i (PoF 2024 Fig. 12)
    end
end