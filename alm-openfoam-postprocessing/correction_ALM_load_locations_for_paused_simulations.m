% correction_ALM_load_locations_for_paused_simulations.m - script: merge turbinesFoam actuator-line element output
% of an interrupted and restarted ALM run. After a restart turbinesFoam writes postProcessing/actuatorLineElements/
% <restart time>/ instead of appending to .../0/; this script concatenates the first 916 rows of each file in 0/
% (rows up to the restart, beyond which the two overlap) with the full restart file and writes the result to 0_new/.
% Case: X_rotor_full/XRotor_new_P0_lowerP0_epsilon2_turb_refined_corrected (same case family as the PoF 2024
% X-Rotor runs, beta = 0; not confirmed that the merged 0_new/ files were used for a publication), restart at
% t = 25.0068 s, 18 elements per blade, upper blade = blade1, lower blade = blade3.
% NOTE: hard-coded absolute paths (O: drive) and row count 916; the 0_new/ folder must exist.
% NOTE: the lower-blade loop reads filename_upper_source/target (blade1) instead of the blade3 file names it builds,
% so as stored every blade3 output file receives the data of the LAST blade1 element (the names left over from
% the upper-blade loop).
%% Script to add all the additional time-step ALM load parameters back to the 0 timestep files

%This happens if the simulation gets interrupted and the files are saved in
%a different folder after restart - which loses some of the azimuth
%information

n_el = 18;  % number of actuator-line elements per blade

%Loading the source filepath
path_source = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon2_turb_refined_corrected/postProcessing/actuatorLineElements/25.0068/', 0, 0);  % folder written after the restart (start time 25.0068 s)


% %Loop to go through each file in the folder - upper blade
% Upper blade (blade1): for each element, concatenate the pre-restart rows of 0/ with the restart folder data.
for i = 1:n_el

    %Set the names for the filenames of the source and the target
    filename_upper_source = sprintf(append(path_source,'turbine.blade1.element%g.csv'), i-1);
    filename_upper_target = sprintf(append(path_source,'../0/turbine.blade1.element%g.csv'), i-1);  % original output folder 0/ (pre-restart data)
    
    %Read source and target tables
    data_source = readtable(filename_upper_source);
    data_target = readtable(filename_upper_target);
    
    %Create the new destination path
    path_destination = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon2_turb_refined_corrected/postProcessing/actuatorLineElements/0_new/', 0, 0);  % output folder for the merged files
    filename_upper_destination =  sprintf(append(path_destination,'turbine.blade1.element%g.csv'), i-1);
    
    %Combine the source and target data, such that the values are not repeated
    data_destination = [data_target(1:916,:); data_source;];  %916 was the row beyond which the data overlapped a bit
    
    writetable(data_destination, filename_upper_destination)

end

% %Loop to go through each file in the folder - lower blade
% Lower blade (blade3). NOTE: the two readtable calls below use the upper-blade file names (see header).
for i = 1:n_el

    %Set the names for the filenames of the source and the target
    filename_lower_source = sprintf(append(path_source,'turbine.blade3.element%g.csv'), i-1);
    filename_lower_target = sprintf(append(path_source,'../0/turbine.blade3.element%g.csv'), i-1);
    
    %Read source and target tables
    data_source = readtable(filename_upper_source);  % NOTE: upper-blade file name
    data_target = readtable(filename_upper_target);  % NOTE: upper-blade file name
    
    %Create the new destination path
    path_destination = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_new_P%g_lowerP%g_epsilon2_turb_refined_corrected/postProcessing/actuatorLineElements/0_new/', 0, 0);
    filename_lower_destination =  sprintf(append(path_destination,'turbine.blade3.element%g.csv'), i-1);
    
    %Combine the source and target data, such that the values are not repeated
    data_destination = [data_target(1:916,:); data_source;];  %916 was the row beyond which the data overlapped a bit
    
    writetable(data_destination, filename_lower_destination)

end
