% plot_polar_comparison.m - compares NACA0021 lift polars at low Reynolds number (Re ~ 8e4) from literature
% with the author's own XFOIL polars, and writes polar tables for the actuator-line (ALM, turbinesFoam) runs.
% Although stored in the 0.6 m X-Rotor folder, the first figure (NACA0021_polar_comparison.eps) corresponds to
% WES 2025 Fig. 5 (Giri Ajay, Bensason, De Tavernier, Wind Energ. Sci. 10, 1829-1847: Cl vs. alpha at
% Re = 81e3; Jacobs (1931) and Sheldahl & Klimas (1981) experiments as markers, XFOIL polars of Melani et al.
% (2019) dashed blue (the code plots their Ncrit = 11 curve), Sanvito et al. (2021) orange, XFOIL Ncrit = 4 used in the study solid red). The script
% additionally draws the thin-airfoil line Cl = 2*pi*alpha.
% The 0.6 m lab-scale ALM study of this folder is part of the PhD thesis (lab-scale ALM validation), author-confirmed.
% Sections:
%   1. read digitised datasets of Melani et al. (2019), AIP Conf. Proc. 2191, 020111 (columns: Jacobs, S&K, XFOIL
%      Ncrit 7/9/11, each as alpha [deg], Cl pairs) and other polars (SNL 360-deg, Sanvito, a 9e4 polar of
%      uncertain origin, own XFOIL Ncrit 4 and 8)
%   2. plot Cl(alpha) comparison -> <path_name>/NACA0021_polar_comparison.eps
%   3. write own XFOIL Ncrit 8, Re 8e4 polar (360-deg extrapolated; '_360_V' in the file name, presumably Viterna) in turbinesFoam format
%      '(alpha cl cd)' -> polars/NACA0021_Re8e4_xfoil_ncrit8
%   4. write a Re 3e4 polar in the same format -> polars/NACA0021_Re3e4_xfoil_ncrit8
%   5. plot the own XFOIL Ncrit 4 polar at Re 3e4 (0.6 m rotor Reynolds number; export commented out)
% Inputs: polars/*.csv/.dat/.txt (relative), colour.mat, tud.mat.
% NOTE: path_name is a hard-coded absolute OneDrive path of the author's machine - adapt before running.
% Columns of the polar files are taken from the code; header-line counts are file-specific.
%% Script to compare the polars from the paper P. Melani et. al., AIP Conference proceedings (2019). 
% 
% This paper contains dataset information of experimental and numerical analysus of NACA0021 airofoil

%The data set extracted from this paper pertains to Re = 80K even though
%the experiments are done for a chord based Re of 30K. This ignorance of
%the error between these two datasets is because the insignificant
%difference between the two Reynolds value.


% They are all compared with X-Foil or experimental polars of Re = 80K
% (average)

clear all

load tud
load colour

%Path for the figures to be exported
path_name = 'C:\Users\adhyanthgiriaj\OneDrive - Delft University of Technology\PhD Content\Publications\Journals\Validation of lab scale X-Rotor (0.6m) wake with CACTUS and ALM\figures\';  % NOTE: hard-coded absolute output path (author's OneDrive)
%% Reading the data from the paper

% Digitised data of Melani et al. (2019); row 1 is a header row, hence 2:end. Each dataset is an
% (alpha [deg], Cl [-]) column pair; the XFOIL columns are truncated to their valid (non-empty) length.
data = readmatrix("polars/datasets_PMelani_NACA0021_paper.csv");

polar_jacobs.alpha = data(2:end,1);
polar_jacobs.cl = data(2:end,2);

polar_sk.alpha = data(2:end,3);
polar_sk.cl = data(2:end,4);

polar_xfl_n7.alpha = data(2:end,5);
polar_xfl_n7.cl = data(2:end,6);
polar_xfl_n7.alpha = polar_xfl_n7.alpha(1:57);
polar_xfl_n7.cl = polar_xfl_n7.cl(1:57);

polar_xfl_n9.alpha = data(2:end,7);
polar_xfl_n9.cl = data(2:end,8);
polar_xfl_n9.alpha = polar_xfl_n9.alpha(1:64);
polar_xfl_n9.cl = polar_xfl_n9.cl(1:64);

polar_xfl_n11.alpha = data(2:end,9);
polar_xfl_n11.cl = data(2:end,10);
polar_xfl_n11.alpha = polar_xfl_n11.alpha(1:60);
polar_xfl_n11.cl = polar_xfl_n11.cl(1:60);


%% Read data from Sandia polars

% Sandia (SNL) 360-deg NACA0021 polar at Re = 0.081e6, Ncrit 9, 360-deg extrapolated (not plotted).
data = readmatrix("polars/NACA_0021_NACA_0021_Re0.081_M0.00_N9.0_360_V_SNL.dat", NumHeaderLines=12, ExpectedNumVariables= 3);

polar_snl.alpha = data(:,1);
polar_snl.cl = data(:,2);

%% Read data from Andrea Sanvito
% Polar of Sanvito et al. (2021) at Re = 80e3: alpha [deg], Cl, Cd.
data = readmatrix("polars/NACA0021_Re80e3_sanvito.txt");

polar_sanvito.alpha = data(:,1);
polar_sanvito.cl = data(:,2);
polar_sanvito.cd = data(:,3);

%% Read data from possibly Bruce Leblanc?
% 9e4 polar (columns 2-4 = alpha, Cl, Cd); origin uncertain per the section title, not plotted.
data = readmatrix("polars/NACA0021_9e4");

polar_leblanc.alpha = data(:,2);
polar_leblanc.cl = data(:,3);
polar_leblanc.cd = data(:,4);


%% Reading my own polars done with XFOIL with Ncrit of 4

% Own XFOIL polar, Re = 81e3, Ncrit = 4 (the polar used in WES 2025): alpha [deg], Cl, Cd.
data = readmatrix("polars/NACA_0021_Re0.081_Ncrit_4.dat", NumHeaderLines=14, ExpectedNumVariables= 4);

polar_aga_ncrit4.alpha = data(:,1);
polar_aga_ncrit4.cl = data(:,2);
polar_aga_ncrit4.cd = data(:,3);

%% Reading my own polars done with XFOIL with Ncrit of 8

% Own XFOIL polar, Re = 80e3, Ncrit = 8 (not plotted).
data = readmatrix("polars/NACA_0021_NACA_0021_Re0.080_M0.00_N8.0_AGA.dat", NumHeaderLines=14, ExpectedNumVariables= 4);

polar_aga_ncrit8.alpha = data(:,1);
polar_aga_ncrit8.cl = data(:,2);
polar_aga_ncrit8.cd = data(:,3);

%% Thin airfoil theory
% Thin-airfoil theory: Cl = 2*pi*alpha [alpha in rad], alpha = 0..30 deg.
a = linspace(0, 30, 60);
cl = 2*pi*deg2rad(a);

%% PLot all the polars to compare the values effectively

NACA0021_comparison = figure(position=[0, 50, 500, 400], Renderer="painters");

% plot(polar_leblanc.alpha, polar_leblanc.cl, DisplayName='Leblanc', Color=colour.red);
hold on


% plot(polar_snl.alpha, polar_snl.cl, '--', DisplayName='SNL', Color=colour.light_orange);
plot(polar_jacobs.alpha, polar_jacobs.cl, 's', DisplayName='Jacobs (1931)', Color=colour.black);
plot(polar_sk.alpha, polar_sk.cl, 's', DisplayName='S & K (1981)', Color=colour.light_green);
% plot(polar_xfl_n7.alpha, polar_xfl_n7.cl, '.-', DisplayName='XFOIL N_{crit} = 7', Color=colour.pastel_light_blue);
% plot(polar_xfl_n9.alpha, polar_xfl_n9.cl, '--', DisplayName='XFOIL_N_{crit} = 9', Color=colour.pastel_blue);
plot(polar_xfl_n11.alpha, polar_xfl_n11.cl, '--', DisplayName='XFOIL N_{crit} = 11', Color=colour.pastel_dark_blue);
plot(polar_sanvito.alpha, polar_sanvito.cl, DisplayName='Sanvito et.al. (2021) ', Color=colour.orange);
plot(a, cl,'--', DisplayName = 'Thin airfoil theory', Color = colour.black)


plot(polar_aga_ncrit4.alpha, polar_aga_ncrit4.cl, '-', LineWidth=2, DisplayName='XFOIL N_{crit} = 4', Color=colour.red);
%plot(polar_aga_ncrit8.alpha, polar_aga_ncrit8.cl, '--', LineWidth=1.25, DisplayName='XFOIL N_{crit} = 8', Color=colour.grey);
grid on
xlim([0, 25])
ylim([0, 1.2])
legend(Location='northoutside', NumColumns=3)
xlabel('$\alpha$ [$^\circ$]', Interpreter='latex')
ylabel('$C_l [-]$', Interpreter='latex')
exportgraphics(NACA0021_comparison, append(path_name, 'NACA0021_polar_comparison.eps'));



%% Write my polar -- NACA0021 XFOIL Ncrit8 Re80K into the file format for ALM

%Read the 360 degree extrapolated polar
% 360-deg extrapolated own XFOIL polar (Ncrit 8, Re 8e4): alpha [deg], Cl, Cd.
data = readmatrix("polars/NACA_0021_NACA_0021_Re0.080_M0.00_N8.0_360_V_AGA.dat", NumHeaderLines=14, ExpectedNumVariables= 3);

polar_aga360_n8.alpha = data(:,1);
polar_aga360_n8.cl = data(:,2);
polar_aga360_n8.cd = data(:,3);

% turbinesFoam (OpenFOAM dictionary) style table, one '(alpha cl cd)' entry per line.
% NOTE: the header line says 'Reynolds number: 1.5e7' although the polar is for Re = 8e4 (comment text only);
% the loop stops at length-1 (last row omitted); the '%.2g' format keeps only 2 significant digits of
% alpha (e.g. 12.7 -> 13, 127 -> 1.3e+02, -180 -> -1.8e+02) - check the written file before use.
fileid = fopen("polars/NACA0021_Re8e4_xfoil_ncrit8", "w");
fprintf(fileid, "// Title: NACA0021_Re8e4\n");
fprintf(fileid, "// Reynolds number: 1.5e7\n");
fprintf(fileid, "// (alpha\tcl\tcd )\n");
for i = 1:length(polar_aga360_n8.alpha)-1
    formatspec = '(%.2g\t%.4g\t%.4g )\n';
    fprintf(fileid, formatspec, polar_aga360_n8.alpha(i), polar_aga360_n8.cl(i), polar_aga360_n8.cd(i));
end
fclose(fileid);


%% Write my polar -- NACA0021 Re 3e4

%Read the 360 degree extrapolated polar
% Re = 3e4 polar (columns 2-4 = alpha, Cl, Cd), written with full precision ('%g').
data = readmatrix("polars/NACA0021_Re3e4", NumHeaderLines=1);

polar_aga360_n8_Re3e4.alpha = data(:,2);
polar_aga360_n8_Re3e4.cl = data(:,3);
polar_aga360_n8_Re3e4.cd = data(:,4);

fileid = fopen("polars/NACA0021_Re3e4_xfoil_ncrit8", "w");
fprintf(fileid, "// Title: NACA0021_Re3e4\n");
fprintf(fileid, "// Reynolds number: 3e4\n");
fprintf(fileid, "// (alpha\tcl\tcd )\n");
for i = 1:length(polar_aga360_n8_Re3e4.alpha)
    formatspec = '(%g\t%g\t%g)\n';
    fprintf(fileid, formatspec, polar_aga360_n8_Re3e4.alpha(i), polar_aga360_n8_Re3e4.cl(i), polar_aga360_n8_Re3e4.cd(i));
end
fclose(fileid);

%% PLot all the polars to compare the values effectively for Re = 30K

%Read the polars
% Own XFOIL polar at Re = 30e3, Ncrit = 4 (0.6 m X-Rotor operating Reynolds number).
data = readmatrix("polars/NACA 0021_NACA_0021_Re0.030_M0.00_N4.0.txt", NumHeaderLines=11);

polar_aga_ncrit4_low_re.alpha = data(:,1);
polar_aga_ncrit4_low_re.cl = data(:,2);
polar_aga_ncrit4_low_re.cd = data(:,3);

NACA0021_comparison = figure(position=[0, 50, 500, 400], Renderer="painters");

% plot(polar_leblanc.alpha, polar_leblanc.cl, DisplayName='Leblanc', Color=colour.red);
hold on

plot(polar_aga_ncrit4_low_re.alpha, polar_aga_ncrit4_low_re.cl, '-', LineWidth=2, DisplayName='XFOIL N_{crit} = 4', Color=colour.red);
% %plot(polar_aga_ncrit8.alpha, polar_aga_ncrit8.cl, '--', LineWidth=1.25, DisplayName='XFOIL N_{crit} = 8', Color=colour.grey);
grid on
xlim([0, 30])
ylim([0, 1.4])
legend(Location='northoutside', NumColumns=3)
xlabel('$\alpha$ [$^\circ$]', Interpreter='latex')
ylabel('$C_l [-]$', Interpreter='latex')
% exportgraphics(NACA0021_comparison, append(path_name, 'NACA0021_polar_comparison_low_re.eps'));