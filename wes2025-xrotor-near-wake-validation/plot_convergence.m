% plot_convergence.m - convergence of the CACTUS solution with the number of rotor revolutions.
% WES 2025 (Giri Ajay, Bensason, De Tavernier, Wind Energ. Sci. 10, 1829-1847), Appendix A, Fig. A5
% ('Convergence plot of power and thrust', log y axis): the change of C_P and C_T between successive
% revolutions is plotted; the paper uses 10 revolutions because the change is negligible beyond the 8th.
% Input : CACTUS per-revolution output '<case>_RevData.csv' (one row per revolution) of the baseline case
%         (U_inf = 4 m/s, lambda = 4, beta = 0 deg, 72 azimuthal steps per revolution, dynamic stall on).
%         Hard-coded absolute path on drive O: (author's machine) - adapt before running.
% Needs  : colour.mat, tud.mat (colour structs) on the MATLAB path.
% Output : figures_publication/Convergence_plot.eps
%% Script to plot the convergence of the solution from the rev-data file of CACTUS
clear all
close all

%% Load the colours
load colour.mat
load tud.mat

%% Read the rev-data
path_cactus_72_theta_DS = 'O:\CACTUS_data\low_resolution_72_theta_DS_flowfield\';  % NOTE: hard-coded absolute path to the CACTUS output folder
filenamePowerCACTUS = append(path_cactus_72_theta_DS, 'xrotor_U4_TSR40_pitch_0_72_theta_DS_RevData.csv');
data = readmatrix(filenamePowerCACTUS);

% Columns of the CACTUS RevData file: 1 = revolution number, 2 = rotor power coefficient C_P [-],
% 5 = streamwise (x) force coefficient, used here as thrust coefficient C_T [-]
% (column meanings as in the standard CACTUS RevData header; check the header of your file).
rev = data(:,1);
power = data(:,2);
thrust = data(:,5);

% Change between consecutive revolutions, Delta C(n) = C(n) - C(n-1), length Nrev-1.
power_diff = diff(power);
thrust_diff = diff(thrust);

%% Plot
path_figures = 'figures_publication/';  % output folder for the publication figures (relative to the working directory)
convergence = figure();
yyaxis left

% The negative change is plotted on a log axis: only revolutions where the coefficient decreased
% (positive -Delta) are visible.
plot(rev(2:end), -power_diff,LineStyle='-');
yscale log
ylabel('$\Delta C_P$ [-]', 'FontSize', 12, 'Interpreter', 'latex')
yyaxis right

plot(rev(2:end), -thrust_diff,LineStyle='--');
yscale log
ylabel('$\Delta C_T$ [-]', 'FontSize', 12, 'Interpreter', 'latex')
xlabel('Revolutions [-]', 'FontSize', 12, 'Interpreter', 'latex')

exportgraphics(convergence, sprintf(append(path_figures, 'Convergence_plot.eps')), 'ContentType', 'vector');