% QBlade_convergence_plot.m - azimuthal-discretisation convergence of the QBlade rotor power coefficient.
% Plots C_P from QBlade runs with 36, 60, 72 and 144 time steps per revolution (10, 6, 5 and 2.5 deg
% per step) on the left axis, and on the right axis the % difference of each C_P relative to the finest
% run (144 steps). Supports the choice of 72 azimuthal steps per revolution stated in Sect. 2.2 of
% WES 2024 (A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024); the plot itself
% is not one of the numbered figures of the published paper.
% The C_P values are hard-coded (copied from the QBlade outputs); the operating point (lambda, beta) is not
% recorded in this script. Output: figures/QBlade_Power_Convergence.eps (folder must exist).
%Plot to generate the CP convergence for QBlade
clear all

time = 9.8180389e+01;  % simulated time [s] (not used below)
cp_deg_10 = 4.8528579e-01;  % C_P with 10 deg azimuthal step (36 steps/rev)
cp_deg_2p5 = 4.7752368e-01;  % C_P with 2.5 deg step (144 steps/rev, reference)
cp_deg_5 = 4.7850043e-01;  % C_P with 5 deg step (72 steps/rev, used in the paper)
cp_deg_6 = 4.7919342e-01;  % C_P with 6 deg step (60 steps/rev)

% Steps per revolution and the matching C_P values (same order: 10, 6, 5, 2.5 deg per step).
azimuth_disc = [36 60 72 144];
cp = [cp_deg_10 cp_deg_6 cp_deg_5 cp_deg_2p5];
% Relative C_P difference w.r.t. the finest discretisation (144 steps), in percent:
% dC_P = (C_P - C_P,144) / C_P,144 * 100.
diff_cp = [cp(1)-cp(end) cp(2)-cp(end) cp(3)-cp(end) cp(4)-cp(end)]./cp(end)*100;

Convergence = figure(1);
yyaxis left
plot(azimuth_disc, cp, 'o', 'DisplayName', 'C_p', 'LineWidth', 1.5);
xlabel('Azimuthal discretization (steps per revolution)');
ylabel('$C_p$', 'interpreter', 'latex');
xticks([36 60 72 144])
ylim([0.47, 0.49])
yticks([0.47:0.002:0.49])
yyaxis right
p = plot(azimuth_disc, diff_cp, 'o', 'DisplayName', '\Delta C_p');
p.MarkerFaceColor = [1 0.5 0];
ylabel('$\Delta C_p [\%]$', 'interpreter', 'latex');
ylim([-0.2, 1.8])
grid on
legend()
saveas(Convergence, 'figures/QBlade_Power_Convergence.eps', 'epsc');