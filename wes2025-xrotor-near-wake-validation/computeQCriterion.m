% computeQCriterion.m - Q-criterion of a 3D velocity field on a regular grid (vortex identification).
% Q = computeQCriterion(U, V, W, grid_x, grid_y, grid_z)
%   U, V, W : 3D arrays (meshgrid layout: dim1 = y, dim2 = x, dim3 = z) of the velocity components.
%             Callers pass CACTUS velocities normalised by U_inf (total u/U_inf = induced/U_inf + 1, v/U_inf, w/U_inf) [-]
%   grid_x, grid_y, grid_z : scalar grid spacings in x, y, z (callers pass the hard-coded values 0.0248, 0.0198,
%             0.0149; their length unit is not stated in the callers. With velocities /U_inf, Q is non-dimensional
%             (Q*D^2/U_inf^2) only if these are spacings /D; if they are in metres, Q has units 1/m^2. Check them
%             against diff(unique(CACTUS_3D.x)) etc. of the 101^3 grid before re-using the thresholds.)
%   Q : 3D array, same size as U. Q > 0 where rotation dominates strain (vortex cores).
% Formula: Q = 0.5*(||Omega||^2 - ||S||^2), S = 0.5*(grad u + grad u^T) (strain rate),
% Omega = 0.5*(grad u - grad u^T) (rotation rate), ||.|| = Frobenius norm.
% NOTE: (1) the comment on the first line says lambda2, but the function computes Q.
% (2) gradient(U, grid_x) applies the single spacing grid_x to all three directions of U (likewise grid_y for V,
% grid_z for W). The diagonal terms du/dx, dv/dy, dw/dz therefore get the right spacing, but the cross
% derivatives (du/dy, du/dz, dv/dx, dv/dz, dw/dx, dw/dy) are scaled with the wrong one unless the spacings
% are equal in x, y and z (the callers pass three different values).
% (3) the rotation term uses Omega_xy^2+Omega_xz^2+Omega_yz^2, whereas the full Frobenius norm of the
% antisymmetric tensor is 2*(Omega_xy^2+Omega_xz^2+Omega_yz^2); the strain term does include the factor 2.
% The resulting Q is therefore biased towards negative values compared with the textbook definition; the
% isosurface thresholds used by the callers (Q = 3 and 0.5) apply to Q as computed here.
% Called by plot_validation_paper_contours.m and plot_validation_paper_1p5D_xrotor_induction_vol.m (WES 2025).
function Q = computeQCriterion(U, V, W, grid_x, grid_y, grid_z)
    % Computes the lambda2 criterion from the cartesian velocity 
    % field u,v,w and the grid spacing grid_h
    % Velocity gradients. For meshgrid arrays MATLAB's gradient returns [d/dx (dim 2), d/dy (dim 1), d/dz (dim 3)],
    % hence the names dxU = du/dx, dyU = du/dy, dzU = du/dz, etc.
    [dxU, dyU, dzU] = gradient(U, grid_x);
    [dxV, dyV, dzV] = gradient(V, grid_y);
    [dxW, dyW, dzW] = gradient(W, grid_z);
    % Strain-rate tensor S_ij = 0.5*(du_i/dx_j + du_j/dx_i): diagonal and off-diagonal components.
    S_xx = dxU;
    S_yy = dyV;
    S_zz = dzW;
    S_xy = 0.5 * (dyU + dxV);
    S_xz = 0.5 * (dzU + dxW);
    S_yz = 0.5 * (dzV + dyW);
    % Rotation-rate tensor Omega_ij = 0.5*(du_i/dx_j - du_j/dx_i): independent off-diagonal components
    % (Omega_xy = 0.5*(du/dy - dv/dx) = -0.5*omega_z, Omega_xz = +0.5*omega_y, Omega_yz = -0.5*omega_x).
    Omega_xy = 0.5 * (dyU - dxV);
    Omega_xz = 0.5 * (dzU - dxW);
    Omega_yz = 0.5 * (dzV - dyW);
    % Q = 0.5*(sum Omega_ij^2 - sum S_ij^2); see NOTE (3) in the header about the factor 2 on the rotation term.
    Q = 0.5 * ((Omega_xy.^2 + Omega_xz.^2 + Omega_yz.^2) - ...
               (S_xx.^2 + S_yy.^2 + S_zz.^2 + 2*(S_xy.^2 + S_xz.^2 + S_yz.^2)));
end