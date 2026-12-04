% calculate_streamwise_momentum_budgets.m - wake-integrated streamwise momentum recovery terms on cross-stream
% (Y-Z) planes, Phys. Fluids 2024 Sec. III E, Eqs. (4)-(5), Fig. 10.
% (The '%% Function to calculate the available power' title below is a copy-paste leftover.)
% The RANS streamwise momentum equation divided by u (Bachant & Wosnik approach) gives the terms
%   lateral advection    = -(v/u) du/dy
%   vertical advection   = -(w/u) du/dz
%   turbulent transport  = (nu_T/u) (d2u/dy2 + d2u/dz2)  (eddy-viscosity form, Eq. 5, in-plane Laplacian only)
%   viscous transport    = (nu/u) (d2u/dy2 + d2u/dz2)    (computed but neglected in the paper)
% Each term is integrated over the wake area, defined as the region inside the u/U_inf = 0.99 contour, and
% normalised by 1/(D U_inf):  term_int = int int_wake term dy dz / (D U_inf)  [-].
% The streamwise pressure-gradient term is not evaluated (the paper does not discuss it).
% geom_struct = calculate_streamwise_momentum_budgets(geom_struct, yq, zq, location, U, D)
%   geom_struct : [n_loc x 3] struct array, row i = cross plane location(i) (X/L = 0..10), column j = pitch
%                 -10/0/+10 deg. Uses .uq .vq .wq [m/s], .pq, .epsilonq, .kq (masked but unused), .nutq [m^2/s]
%                 on the (yq, zq) grid.
%   yq, zq      : [nz x ny] uniform meshgrid of Y and Z [m]
%   location    : plane positions (only its length is used);  U : U_inf [m/s];  D : rotor diameter [m]
% Output: adds gradient fields .u_y, .u_z, .u_yy, .u_zz [1/s, 1/(m s)] and the scalars .lateral_component,
%   .vertical_component, .turb_transport_component, .viscous_transport_component [-].
% Called by plotting_ALM_full_lower_pitched.m (its momentum-recovery bar figure matches PoF 2024
% Fig. 10 by content; the stored script saves it locally as figures/Momentum_flux.png, not into the paper folder).
% NOTE: gradient(u_z, grid_z) with one output returns the derivative along the 2nd array dimension (across the
% columns, i.e. the Y direction here, with grid_z used as spacing),
% so .u_zz as coded is d/dy(du/dz) rather than d2u/dz2. Also C(:,2:end) treats the whole contour matrix as one
% polygon; if the 0.99 contour has several pieces, their header columns are included as vertices.
%% Function to calculate the available power for a rotor configuration

function [geom_struct] = calculate_streamwise_momentum_budgets(geom_struct, yq, zq, location, U, D)

%% Streamwise momentum budget

for i = 1:length(location)
    for j = 1:3  % j = pitch case index (-10, 0, +10 deg)
        % Preallocation (overwritten by the gradient calls below).
        %initialise the gradients
        geom_struct(i,j).u_y = zeros(length(yq));
        geom_struct(i,j).u_z = zeros(length(yq));
        geom_struct(i,j).u_yy = zeros(length(yq));
        geom_struct(i,j).u_zz = zeros(length(yq));

        % Get the grid spacing
        grid_y = max(diff(yq(1,:)));  % grid spacing in Y [m]
        grid_z = max(diff(zq(:,1)));  % grid spacing in Z [m]

        % First derivatives [1/s]: 1st output of gradient = du/dy (2nd array dimension, across columns), 2nd output =
        % du/dz (1st array dimension, down the rows); then second derivatives.
        [geom_struct(i,j).u_y, geom_struct(i,j).u_z] = gradient(geom_struct(i,j).uq, grid_y, grid_z);
        [geom_struct(i,j).u_yy, ] = gradient(geom_struct(i,j).u_y, grid_y);  % d2u/dy2 [1/(m s)]
        [geom_struct(i,j).u_zz, ] = gradient(geom_struct(i,j).u_z, grid_z);  % intended d2u/dz2; see NOTE in header (first output of gradient is the Y-derivative)

        % Wake boundary: the u/U_inf = 0.99 contour, extracted from an invisible figure.
        %Obtain coordinates for the contour
        fig = figure('Visible','off');
        C = contour(yq, zq, geom_struct(i,j).uq/U, [0.99 0.99]);

        % Extract the coordinates from the contour matrix C
        x_contour = C(1, 2:end);  % Y coordinates of the contour (header column skipped)
        y_contour = C(2, 2:end);  % Z coordinates of the contour
        close(fig)

        mask = inpolygon(yq(:,:), zq(:,:), x_contour, y_contour);  %This gives a mask that returns 1 if the point lies inside moving window
        %Obtaining parameters only inside the mask
        U_masked = geom_struct(i,j).uq.*mask;  %velocity_streamwise
        V_masked = geom_struct(i,j).vq.*mask;  %velocity_lateral
        W_masked = geom_struct(i,j).wq.*mask;  %velocity_vertical
        P_masked = geom_struct(i,j).pq.*mask;  %pressure
        epsilon_masked = geom_struct(i,j).epsilonq.*mask;  %turbulence dissipation rate
        nut_masked = geom_struct(i,j).nutq.*mask;  %turbulence viscosity
        k_masked = geom_struct(i,j).kq.*mask;  %tke

        %Laplacian terms for the turbulence and viscosity transport terms
        U_y_masked = geom_struct(i,j).u_y.*mask;  %Gradient in Y
        U_z_masked = geom_struct(i,j).u_z.*mask;  %Gradient in Z
        U_yy_masked = geom_struct(i,j).u_yy.*mask;  %laplacian yy
        U_zz_masked = geom_struct(i,j).u_zz.*mask;  %laplacian zz

        y = yq(1,:);  % lateral coordinate vector [m]
        z = zq(:,1);  % vertical coordinate vector [m]
        
        nu_fluid = 1.48e-5.*ones(length(yq)).*mask;  % kinematic viscosity of air nu = 1.48e-5 m^2/s inside the wake, 0 outside

        % Divide by the local streamwise velocity u (the 'weighting' of Eq. 4); points outside the wake give 0/0 = NaN
        % and are set to 0.
        %Applying the weighting parameter here
        U_y_masked = U_y_masked./U_masked;
        U_y_masked(isnan(U_y_masked)) = 0;

        U_z_masked = U_z_masked./U_masked;
        U_z_masked(isnan(U_z_masked)) = 0;

        nut_masked = nut_masked./U_masked;
        nut_masked(isnan(nut_masked)) = 0;

        nu_fluid = nu_fluid./U_masked;
        nu_fluid(isnan(nu_fluid)) = 0;

        %Integrating the terms
        lateral_component = trapz(y, trapz(z, -V_masked.*U_y_masked.*1/(D*U)));  %All the 0 velocites would not contribute to the integration at all  % int int -(v/u) du/dy dA / (D U_inf)
        vertical_component = trapz(y, trapz(z, -W_masked.*U_z_masked.*1/(D*U)));  % int int -(w/u) du/dz dA / (D U_inf)
        turb_transport_component = trapz(y, trapz(z, nut_masked.*(U_yy_masked + U_zz_masked).*1/(D*U)));  % int int (nu_T/u) Lap(u) dA / (D U_inf)
        viscous_transport_component = trapz(y, trapz(z, nu_fluid.*(U_yy_masked + U_zz_masked).*1/(D*U)));  % int int (nu/u) Lap(u) dA / (D U_inf) (not plotted)

        %Assigning new values to the structure
        geom_struct(i,j).lateral_component = lateral_component;
        geom_struct(i,j).vertical_component = vertical_component;
        geom_struct(i,j).turb_transport_component = turb_transport_component;
        geom_struct(i,j).viscous_transport_component = viscous_transport_component;

    end
end