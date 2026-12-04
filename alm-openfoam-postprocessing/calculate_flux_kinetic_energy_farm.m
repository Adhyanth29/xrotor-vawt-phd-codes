% calculate_flux_kinetic_energy_farm.m - line-integrated advective flux of streamwise mean kinetic energy through
% the control surfaces S1-S4 of the wind-farm case (JRSE 2026 Sec. III D, advective part of Eq. (5), Fig. 7).
%   Q_adv(X) = int (0.5 u^2) * u_n ds / (U_ref^3 * L_i),  u_n = v on lateral surfaces (S1 leeward Y = -D/2,
%   S3 windward Y = +D/2), u_n = w on vertical surfaces (S2 at the lower tips, S4 at the upper tips).
%   Only the streamwise MKE 0.5*u^2 is used here (v^2, w^2 commented out), following JRSE 2026 Eq. (4)-(5).
% geom_struct = calculate_flux_kinetic_energy_farm(geom_struct, xq, yq, U, AR, D, max, min, type)
%   geom_struct : [2 x 3] struct array (h_abl_lat / h_abl_ver); row i = surface (lateral: 1 = S1, 2 = S3;
%                 vertical: 1 = S2 at Z = 30 m, 2 = S4 at Z = 190 m), column j = pitch -10/0/+10 deg.
%                 Uses .uq, .vq, .wq [m/s] interpolated on the (xq, yq) grid.
%   xq    : [n_t x n_x] meshgrid of streamwise X [m] (only size used)
%   yq    : [n_t x n_x] meshgrid of transverse coordinate [m]: Z (from the ground) for lateral X-Z planes,
%           Y for vertical X-Y planes; integration along its first dimension
%   U     : reference velocity U_ref at rotor centre height [m/s] (10 m/s)
%   AR, D : aspect ratio [-] (1) and diameter [m] (160); L_i = D*AR (lateral) or D (vertical)
%   max, min : surface limits normalised by D (caller: Z/D in [30/D, 1+30/D] for lateral, Y/D in [-H/2D, H/2D] for
%           vertical); shadow MATLAB builtins inside this function
%   type  : "lateral" or "vertical"
% Output: adds .ke_flux [1 x n_x] (function of X) [-]. Sign convention 'entering = positive' applied by the caller.
% Called by plot_ALM_windfarm_ABL.m. Turbulent part: calculate_flux_Reynolds_stresses_farm.m.
% NOTE: points outside [min, max] are zeroed in both the integrand and the coordinate vector (yq = yq.*mask)
% rather than removed, so trapz sees jumps between 0 and the first/last valid coordinate; and yq is overwritten
% inside the loop and reused for the next (i, j). Consequences as coded (f = integrand, [a, b] = surface limits):
%   - trapz adds two spurious end segments, 0.5*(a - 0)*f(a) and 0.5*(0 - b)*f(b), to the integral over [a, b]
%     (e.g. a uniform f over Z = 30..190 m returns about half of the true value);
%   - if 0 lies inside [a, b] (vertical surfaces, Y = -H/2..H/2), the zeroed coordinates pass the mask test in all
%     later (i, j) iterations, so the integrand is no longer masked there and the end segments become
%     0.5*(a - 0)*(f_outside + f(a)) and 0.5*(0 - b)*(f(b) + f_outside); only (i, j) = (1, 1) differs.
%   Removing the outside points (e.g. trapz(yq(mask(:,1),1), integrand(mask(:,1),:))) would give the plain integral.
%   The published JRSE 2026 Fig. 7 was produced with this function as stored (author-confirmed), so this NOTE applies to it.
%%Function to evaluate the flux of mean kinetic energy

function [geom_struct] = calculate_flux_kinetic_energy_farm(geom_struct, xq, yq, U, AR, D, max, min, type)

%% Line integral of mean kinetic energy

for i = 1:2
    for j = 1:3  % j = pitch case index (-10, 0, +10 deg); i = surface index
        %Perform the line integration at each downstream location
        geom_struct(i,j).ke_flux = zeros(length(xq(1,:)));  % preallocation (overwritten below)
        % Streamwise mean kinetic energy per unit mass 0.5*u^2 [m^2/s^2].
        k = 0.5*(geom_struct(i,j).uq.^2);% + geom_struct(i,j).vq.^2 + geom_struct(i,j).wq.^2);
        mask = (yq >=min*D & yq<=max*D);  % true inside the transverse extent of the surface
        k = k.*mask;   %This removes all the velocity values outside of the integration surface range
        yq = yq.*mask;
        if type == "lateral"                 %Flag to check which velocity components to use based on integration plane
                dir_vel = geom_struct(i,j).vq;
                len = D*AR;  % lateral surface length = rotor height H [m]
        elseif type == "vertical"
                dir_vel = geom_struct(i,j).wq;
                len = D;  % vertical surface length = D [m]
        end
        dir_vel = dir_vel.*mask;
        integrand = k .* dir_vel;        %Forms the integrand
        integral = trapz(yq(:,1), integrand);    %Integrate along the perpendicular plane to streamwise
        
        geom_struct(i,j).ke_flux = integral./(U^3*len); %Normalise the integration  % normalise by U_ref^3 * L_i (JRSE 2026 Fig. 7)
    end
end