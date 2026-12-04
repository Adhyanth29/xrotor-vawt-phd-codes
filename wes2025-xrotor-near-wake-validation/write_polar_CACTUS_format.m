% write_polar_CACTUS_format.m - writes an artificially scaled NACA0021 polar in the CACTUS airfoil-file format.
% Used for the polar-sensitivity case of WES 2025, Appendix A (Fig. A1, third tile: 'artificial increase in
% C_L and C_D'). Reads an existing CACTUS polar table, multiplies Cl and Cd by a constant factor, keeps Cm,
% and writes a new CACTUS airfoil section file with a fixed header (Re, Boeing-Vertol and Leishman-Beddoes
% dynamic-stall parameters).
% Input : polar file 'NACA_0021_single_15e5' (columns alpha [deg], Cl, Cd, Cm25 [-]; readmatrix skips the text
%         header) in a hard-coded absolute folder on drive O: (author's machine).
% Output: NACA0021_1p5e5_1p5times.dat in the working directory.
% NOTE: the first comment says 'double', the code uses a factor 1.5 (+50 %); WES 2025 Appendix A text
% mentions an increase of 15 %. Check which factor was used for the published case.
% NOTE: the header written below is fixed text (Re = 1.5e5, LB slope 5.371 /rad, critical Cl +-1.031); it is
% not recomputed from the scaled polar. The base polar and header are for Re = 1.5e5, whereas the main runs of
% WES 2025 use an XFOIL polar at Re = 8.1e4 (Ncrit = 4).
%% Script to read the polars and re-write them with double the Cl and Cd values
clear all

%% Read the polar file
path_cactus_polar = 'O:\CACTUS_data\low_resolution_flowfield_fine_phases\';
data = readmatrix(append(path_cactus_polar, 'NACA_0021_single_15e5'));
% Columns of the input polar: alpha [deg], Cl [-], Cd [-], Cm about quarter chord [-].
alpha = data(:,1);
cl = data(:,2);
cd = data(:,3);
cm = data(:,4);

%% Artifically increase the polars
% Scaled polar: Cl_new = 1.5*Cl, Cd_new = 1.5*Cd (Cm unchanged).
cl_new = 1.5*cl;
cd_new = 1.5*cd;

%% Write the polars
filename_source = sprintf('NACA0021_1p5e5_1p5times.dat'); 
% NOTE: the file is opened twice (here and again under '%% Writing the initial text'); the first handle is never closed. Harmless for a
% single run, the second fopen truncates the same file again.
fileid = fopen(filename_source, 'w');

%% Writing the initial text
fileid = fopen(filename_source, 'w');
fprintf(fileid, 'Title: NACA0021\n');
fprintf(fileid, 'Thickness to Chord Ratio: 0.21\n');
fprintf(fileid, 'Zero Lift AOA (deg): 0.0\n');
fprintf(fileid, 'Reverse Camber Direction: 0\n\n');

fprintf(fileid, 'Reynolds Number: 1.5e5\n');
% Dynamic-stall parameters in the CACTUS airfoil-file header: Boeing-Vertol (BV) static stall angles and
% Leishman-Beddoes (LB) lift-curve slope at zero lift [1/rad] and critical lift coefficients.
fprintf(fileid, 'BV Dyn. Stall Model - Positive Stall AOA (deg): 5.0\n');
fprintf(fileid, 'BV Dyn. Stall Model - Negative Stall AOA (deg): -5.0\n');
fprintf(fileid, 'LB Dyn. Stall Model - Lift Coeff. Slope at Zero Lift AOA (per radian): 5.371\n');
fprintf(fileid, 'LB Dyn. Stall Model - Positive Critical Lift Coeff.: 1.031\n');
fprintf(fileid, 'LB Dyn. Stall Model - Negative Critical Lift Coeff.: -1.031\n');
fprintf(fileid, 'AOA (deg) CL CD Cm25\n');

%% Writing the modified polars
% One row per angle of attack: alpha [deg], scaled Cl, scaled Cd, original Cm25.
for i = 1:length(data(:,1))
        lines = sprintf('%0.2f    %0.4f    %0.4f    %0.4f\n', data(i,1), cl_new(i), cd_new(i), cm(i));
        fprintf(fileid, lines);
end
fclose(fileid);

