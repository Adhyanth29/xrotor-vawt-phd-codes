% convert_CACTUS_csv_mat.m - converts CACTUS volumetric field-data CSV files into one .mat file per
% (azimuth, pitch) case for the WES 2025 validation study of the 1.5 m lab-scale X-Rotor
% (Giri Ajay, Bensason, De Tavernier, Wind Energ. Sci. 10, 1829-1847, 2025).
% For each azimuth in phase_list and pitch offset in pitch_list it calls create_CACTUS_field_data_structures.m,
% which reads the CACTUS FieldData CSV of revolution 'rev' and returns
%   CACTUS_X_Rotor : point-cloud struct (x_R, y_R, z_R [m], U_uinf, V_uinf, W_uinf [m/s], induced velocities)
%   CACTUS_3D      : the same field on a regular meshgrid plus vorticity (x, y, z, U, V, W, vortx, vorty, vortz).
% Outputs (MAT v7.3, folder must exist):
%   data_CACTUS_discrete_dynamic_stall_5_bound_trailing/CACTUS_X_Rotor_azimuth_<deg>_pitch_<deg>.mat
%   data_CACTUS_discrete_dynamic_stall_5_bound_trailing/CACTUS_3D_azimuth_<deg>_pitch_<deg>.mat
% These files are read by CACTUS_data_discrete.m and the plotting scripts (which point to similarly named
% folders, e.g. data_CACTUS_discrete_dynamic_stall_72_azimuth/; rename the output folder to match the case).
% NOTE: the CSV folder is a hard-coded absolute path on drive O: (author's machine); the CSV file-name
% pattern is hard-coded in create_CACTUS_field_data_structures.m. The 'Test list' assignments (phase_list = 0; pitch_list = 0;) override
% the full lists, so as committed only azimuth 0 / pitch 0 is converted.
%% Code to create data structures for CACTUS by reading the CSV files and forming a full M x N ...
% structure, where M is the phases and N is the pitch angles
 clear all

 % Case constants (WES 2025, Table 1).
 %% Load constants
D = 1.5;  % rotor diameter at the blade tips D [m]
U = 4;  % freestream velocity U_inf [m/s]
time_step = 72;  % number of CACTUS time steps per revolution (72 -> 5 deg azimuthal step)
phase_list = 0:5:175;  % This is the azimuthal resolution at which the data is saved
pitch_list = -10:10:10;  % blade pitch offsets beta of the upper blades [deg]
tsr = 4;  % tip-speed ratio lambda = Omega*R/U_inf [-]
rev = 9; %We are taking the values from the 9th revolution.
% Alternative / test lists. The two uncommented lines below override phase_list and pitch_list above.
% phase_list = 105:5:135;
% 
% % %Test list
phase_list = 0;
pitch_list = 0;

%% Loading the cactus field data csv locations

path_cactus = 'O:\CACTUS_data\low_resolution_72_theta_DS_80k_Re_N4_5p\';  % NOTE: hard-coded absolute path to the CACTUS FieldData CSV files

%% Convert the CACTUS field data into phase based mat files

% The mat file would be a M x N structure, where M is the number of phases,
% and N is the number of pitch offsets stored, respectively.
for i = 1:length(phase_list)
    for j = 1:length(pitch_list)
        [CACTUS_X_Rotor, CACTUS_3D] = create_CACTUS_field_data_structures(path_cactus, phase_list(i), rev, time_step, U, tsr, pitch_list(j), D/2, 101);  % last two arguments: R = D/2 [m] and grid_size = 101 points per direction of the CACTUS output grid
        save(sprintf('data_CACTUS_discrete_dynamic_stall_5_bound_trailing/CACTUS_X_Rotor_azimuth_%g_pitch_%g', phase_list(i), pitch_list(j)), 'CACTUS_X_Rotor', '-v7.3');
        save(sprintf('data_CACTUS_discrete_dynamic_stall_5_bound_trailing/CACTUS_3D_azimuth_%g_pitch_%g', phase_list(i), pitch_list(j)), 'CACTUS_3D', '-v7.3');
    end
end

