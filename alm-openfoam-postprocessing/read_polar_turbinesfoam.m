% read_polar_turbinesfoam.m - read an airfoil polar in the turbinesFoam text format used in a case's system/ folder.
% [alpha_list, cl_list, cd_list] = read_polar_turbinesfoam(filename)
%   filename   : path of the polar file; the first 3 lines are skipped (header), every following line of the form
%                '(alpha cl cd)' is parsed; lines that do not match (e.g. closing brackets) are ignored
%   alpha_list : [n x 1] angle of attack [deg]
%   cl_list    : [n x 1] lift coefficient [-]
%   cd_list    : [n x 1] drag coefficient [-]
% Used by calculate_hrotor_performance_parameters(_farm).m and calculate_xrotor_performance_parameters.m to
% re-evaluate Cl/Cd from the ALM angle of attack with exactly the polars given to turbinesFoam
% (e.g. NACA0021_Re1p5e7: XFOIL at Re = 1.5e7, Viterna-Corrigan extrapolated).
% Not linked to a publication by itself (helper; see the calling functions' headers for their paper links).
%% Function to read the polar inputs given to turbinesFOAM

function [alpha_list, cl_list, cd_list] = read_polar_turbinesfoam(filename)

% Open the file for reading
fid = fopen(filename, 'r');

% Skip the first three lines
for i = 1:3
    fgetl(fid);
end

% Initialize arrays to store data
polar = [];  % [n x 3] rows of (alpha, cl, cd), grown line by line

% Read the rest of the file
while ~feof(fid)
    % Read each line
    line = fgetl(fid);
    
    % Convert the line to numerical values
    values = sscanf(line, '(%f %f %f)');  % empty if the line is not '(a b c)'
    
    % Append the values to the data array
    polar = [polar; values'];
end

% Close the file
fclose(fid);

% Extract AOA, CL, and CD into separate arrays
alpha_list = polar(:, 1);
cl_list = polar(:, 2);
cd_list = polar(:, 3);

end