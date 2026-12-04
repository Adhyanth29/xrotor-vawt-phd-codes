% create_CACTUS_field_data_structures.m - reads one CACTUS volumetric FieldData CSV file (one time step) and
% returns it in the coordinate system of WES 2025 (Giri Ajay, Bensason, De Tavernier, 2025), both as a point
% cloud and as a regular 3D meshgrid with vorticity. Called by convert_CACTUS_csv_mat.m.
% [cactus, cactus_3D] = create_CACTUS_field_data_structures(path_cactus, phase, rev, time_step, U, tsr, pitch, R, grid_size)
%   path_cactus : folder with the CACTUS FieldData CSV files (char)
%   phase       : rotor azimuth theta of the wanted snapshot within the revolution [deg]
%   rev         : revolution counter: rev*time_step time steps are skipped before the snapshot (scripts use 9, "values from the 9th revolution") [-]
%   time_step   : number of CACTUS time steps per revolution (72) [-] (NOT a time in seconds)
%   U           : freestream velocity U_inf [m/s] (also used in the file name)
%   tsr         : tip-speed ratio lambda [-] (file name uses 10*lambda, e.g. TSR40)
%   pitch       : upper-blade pitch offset beta [deg] (file name)
%   R           : tip radius R = D/2 [m], used to make CACTUS coordinates (normalised by R) dimensional
%   grid_size   : number of field points per direction of the CACTUS output grid (101) [-]
% Outputs (coordinate system of the paper: origin at the cross-beam centre, X streamwise, Y lateral, Z vertical
% up; CACTUS itself uses Y as the vertical rotor axis and Z lateral, hence the swap and sign change below):
%   cactus    : struct of column vectors (grid_size^3 x 1), point cloud in file order
%       x_R, y_R, z_R          : coordinates [m] (despite the '_R' suffix they are dimensional, multiplied by R)
%       U_uinf, V_uinf, W_uinf : velocity components from the CACTUS field file multiplied by U_inf [m/s].
%                                These are treated as INDUCED velocities by all callers (they add U_inf to U
%                                to obtain the total streamwise velocity u).
%   cactus_3D : struct of grid_size x grid_size x grid_size arrays in meshgrid layout (dim1 = y, dim2 = x, dim3 = z)
%       x, y, z                : grid coordinates [m]
%       U, V, W                : induced velocity components interpolated onto the grid [m/s]
%       vortx, vorty, vortz    : vorticity omega = curl(U,V,W) [1/s] (curl of the induced field; the uniform
%                                freestream adds no vorticity)
% NOTE: the 'Example usage' above passes 7 arguments and expects one output; the actual signature has 9 inputs
% and 2 outputs. The CSV file-name pattern (the sprintf that builds 'filename') is hard-coded for the 72-step, dynamic-stall, Re = 80k,
% Ncrit = 4, 5 % case ('_72_DS_80k_4_5p_') - edit it for other CACTUS runs.
%% Function to convert the csv field files to CACTUS mat files

function [cactus, cactus_3D] = create_CACTUS_field_data_structures(path_cactus, phase, rev, time_step, U, tsr, pitch, R, grid_size)
% CREATE_CACTUS_FIELD_DATA_STRUCTURES Generates a data structure from CACTUS field data files.
%
% This function reads field data from CACTUS simulation files and organizes it into a structured format.
%
% Inputs:
%   path_cactus - String specifying the directory path where CACTUS data files are stored.
%   phase       - Integer representing the phase angle of the rotor (in
%   degrees). This goes from 0 to 135 with 45 degree increments
%   rev         - Integer representing the number of rotor revolutions.
%   time_step   - Double specifying the time step interval of the simulation.
%   U           - Double representing the wind speed (in m/s).
%   tsr         - Double representing the tip speed ratio.
%   pitch       - Double representing the blade pitch angle (in degrees).
%   R           - Radius of the rotor
%
% Outputs:
%   cactus      - Struct containing the following fields:
%                 x_R  - dimensional X-coordinate positions of the rotor
%                 y_R  - dimensional Y-coordinate positions of the rotor
%                 z_R  - dimensional Z-coordinate positions of the rotor
%                 U_uinf - dimensional X-component of the induced velocity
%                 V_uinf - dimensional Y-component of the induced velocity
%                 W_uinf - dimensional Z-component of the induced velocity
%
% The function calculates the time-stamp based on the phase, number of revolutions, and time step.
% It then constructs the filename of the CACTUS data file and reads the data using readmatrix.
% The data is extracted and stored in the cactus structure.
%
% Example usage:
%   cactus = create_CACTUS_field_data_structures('path/to/data', 45, 5, 0.1, 12, 7.5, 2);
%
% Author: [Adhyanth Giri Ajay]
% Date: [2024/10/09]

% time_stamp = rev*time_step + phase*(time_step/360) + 1 ;    %This gives us the time-stamp of the file. ...
% %The last term is added as the time-step would be the next value of this
% %current one

% Index of the CACTUS output file: rev*time_step full revolutions + the fraction phase/360 of one
% revolution, in time steps (e.g. rev = 9, 72 steps, phase = 45 deg -> 648 + 9 = 657); theta = 0 is file index rev*72 = 648 (author-confirmed).
time_stamp = rev*time_step + phase*(time_step/360);

% File name, e.g. xrotor_U4_TSR40_p_0_72_DS_80k_4_5p_FieldData_00657 ('00' prefix assumes a 3-digit index).
filename = sprintf('xrotor_U%g_TSR%g_p_%g_72_DS_80k_4_5p_FieldData_00%g', U, tsr*10, pitch, time_stamp);
data = readmatrix(fullfile(path_cactus, filename));

% CACTUS FieldData columns: 1 normalised time, 2 X/R, 3 Y/R (vertical in CACTUS), 4 Z/R (lateral in CACTUS),
% 5-7 velocity components U/U_inf, V/U_inf, W/U_inf in the CACTUS frame.
% Mapping to the paper frame: x = X, y = -Z (lateral, sign flipped), z = Y (vertical); same for velocities.
%Write the values in the required coordinate system
cactus.x_R = data(:,2).*R;
cactus.y_R = -data(:,4).*R;
cactus.z_R = data(:,3).*R;

cactus.U_uinf = data(:,5).*U;
cactus.V_uinf = -data(:,7).*U;
cactus.W_uinf = data(:,6).*U;


%%Reshaping the data
% Reshape the point cloud into grid_size^3 arrays (CACTUS writes the field points of a structured box).
x_reshape = reshape(cactus.x_R, [grid_size, grid_size, grid_size]);
y_reshape = reshape(cactus.y_R, [grid_size, grid_size, grid_size]);
z_reshape = reshape(cactus.z_R, [grid_size, grid_size, grid_size]);
U_reshape = reshape(cactus.U_uinf, [grid_size, grid_size, grid_size]);
V_reshape = reshape(cactus.V_uinf, [grid_size, grid_size, grid_size]);
W_reshape = reshape(cactus.W_uinf, [grid_size, grid_size, grid_size]);


%%Creating meshgrid
% Getting the slice - first need to create a meshgrid
% Regular meshgrid built from the unique coordinate values of each direction.
[x_ndgrid, y_ndgrid, z_ndgrid] = meshgrid(unique((x_reshape)), unique((y_reshape)), unique((z_reshape)));

%%Performing griddata to make sure the velocity values are now in the
%%correct griddata arrangement
% Re-interpolate (griddata, linear) the reshaped data onto the meshgrid so that the array ordering matches
% the meshgrid convention required by curl, slice and isosurface.
U_ndgrid = griddata(x_reshape, y_reshape, z_reshape, U_reshape, x_ndgrid, y_ndgrid, z_ndgrid);
V_ndgrid = griddata(x_reshape, y_reshape, z_reshape, V_reshape, x_ndgrid, y_ndgrid, z_ndgrid);
W_ndgrid = griddata(x_reshape, y_reshape, z_reshape, W_reshape, x_ndgrid, y_ndgrid, z_ndgrid);

%Obtaining vorticity as well
[vortx_ndgrid, vorty_ndgrid, vortz_ndgrid] = curl(x_ndgrid, y_ndgrid, z_ndgrid, U_ndgrid, V_ndgrid, W_ndgrid);  % vorticity components [1/s]: omega_x = dW/dy - dV/dz, etc.

%Saving all the values to the new mesh
cactus_3D.x = x_ndgrid;
cactus_3D.y = y_ndgrid;
cactus_3D.z = z_ndgrid;
cactus_3D.U = U_ndgrid;
cactus_3D.V = V_ndgrid;
cactus_3D.W = W_ndgrid;
cactus_3D.vortx = vortx_ndgrid;
cactus_3D.vorty = vorty_ndgrid;
cactus_3D.vortz = vortz_ndgrid;
