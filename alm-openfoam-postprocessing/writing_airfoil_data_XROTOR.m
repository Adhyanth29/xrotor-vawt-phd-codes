% writing_airfoil_data_XROTOR.m - script: convert X-Rotor airfoil polars from CSV (columns alpha [deg], cl, cd) to
% the turbinesFoam polar text format '(alpha cl cd)', one file per NACA00xx section at Re = 1.5e7.
% Reads  resources/foilData/AerofoilData/NACA00xx_Re1p5e7n9.csv  (relative to the working folder)
% Writes resources/foilData/NACA00xx_Re1p5e7  (a '// Title:' line followed by the data lines).
% The X-Rotor uses NACA0008 (tip) ... NACA0025 (root) sections with linear thickness taper (WES 2024);
% the loop currently only processes naca = 8 (edit the range to regenerate others).
% NOTE: the output file is opened in append mode ('a'): running the script twice duplicates the content.
% Run as a script from the folder containing resources/.
% Not linked to a publication by direct evidence; possibly the polar conversion for the full-scale X-Rotor ALM cases (Phys. Fluids 2024), not confirmed.
%% Code to write the airfoil data in the format of ALM

% Loop over NACA 4-digit thickness numbers (xx = 08..25 for the X-Rotor sections).
for naca = 8:8
    if naca < 10
        filename_source = sprintf('resources/foilData/AerofoilData/NACA000%g_Re1p5e7n9.csv', naca);
        title = sprintf('// Title: NACA000%g_Re1p5e7 \n', naca);  % header line written to the turbinesFoam polar file
        filename_destination = sprintf('resources/foilData/NACA000%g_Re1p5e7', naca);
    else
        filename_source = sprintf('resources/foilData/AerofoilData/NACA00%g_Re1p5e7n9.csv', naca);
        title = sprintf('// Title: NACA00%g_Re1p5e7 \n', naca);
        filename_destination = sprintf('resources/foilData/NACA00%g_Re1p5e7', naca);
    end


    data = readmatrix(filename_source);
    fileid = fopen(filename_destination, 'a');
    fprintf(fileid, title);
    for i = 1:length(data(:,1))
        lines = sprintf('(%0.6f %0.6f %0.6f)\n', data(i,1), data(i,2), data(i,3));  % one '(alpha cl cd)' line per tabulated angle
        fprintf(fileid, lines);
    end
    fclose(fileid);
end