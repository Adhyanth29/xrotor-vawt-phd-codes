% scaling_hrotor.m - script: size the H-Rotor that is equivalent to the X-Rotor for the PoF 2024 comparison
% (Sec. II B, Fig. 2, Table I): same frontal area A = 12 870 m^2, aspect ratio AR = 0.857, lambda = 4 and thrust
% coefficient C_T. The chord is found by interpolating CACTUS C_T(c) of H-Rotors with c = 4..8 m to the X-Rotor C_T.
% Inputs (relative to ALM-OpenFOAM/Adhyanth_cases): cactus.mat (struct array cactus(i_tsr, i_pitch) from the WES 2024
%   CACTUS benchmark, i_tsr over lambda = 3:5, i_pitch over beta = -20:5:20 deg), colour.mat, and CACTUS RevData
%   files H_rotor_full/H_rotor_cactus_sims/hvawt_U12_TSR40_chord_<c>_RevData.csv.
% Output: figure Chord_thrust_relation.eps (PoF 2024 Fig. 2) in the paper's figure folder; workspace values
%   solidity (X-Rotor), chord_h [m], D_h [m], H_h [m] (D = 122.55 m as in PoF 2024 Table I, H = 105.02 m;
%   c_H = 4.61 m is the value hard-coded in the ALM post-processing scripts).
%%This script provides the dimensions of the H-Rotor based on X-Rotor's
%%dimensions
clear all
%% X-Rotor's properties
A = 12870;  % frontal area of the X-Rotor [m^2]
AR = 0.857;  % aspect ratio H/D [-]
D = 150;  % X-Rotor tip diameter [m]
cross_beam = 50;  % cross-beam length (2 x 25 m root radius) [m] (unused)
pitch = -20:5:20;  % pitch angles of the CACTUS database [deg] (unused here)
tsr = 3:5;  % tip-speed ratios of the CACTUS database [-] (unused here)
% X-Rotor frontal-area outline in units of D: root radius 25/150 = 1/6, tips at Y/D = +/-0.5, upper tips at
% Z/D = (100/150) cos(30), lower tips at Z/D = -(65/150) cos(50) (not used further in this script).
xrotor = [-1/6, 0; -0.5, 1/1.5*cos(deg2rad(30)); 0.5, 1/1.5*cos(deg2rad(30)); 1/6, 0; 0.5, -0.65/1.5*cos(deg2rad(50)); -0.5, -0.65/1.5*cos(deg2rad(50)); -1/6, 0];
x = xrotor(:, 1);
y = xrotor(:, 2);


%% Calculation of solidity for X-Rotor - overall geometry

% X-Rotor solidity (PoF 2024 Sec. II D): sigma_X = N * sum_i c_i dH_i / A with N = 2, c_i the mean chord and
% dH_i the height difference of consecutive blade stations (lower blade tip -> root, then upper root -> tip).
chord = [7 7.41 7.82 8.24 8.65 9.06 9.47 9.88 10.29 10.71 11.12 11.53 11.94 12.35 12.76 13.18 13.59 14 10 9.71 9.41 9.12 8.82 8.53 8.24 7.94 7.65 7.35 7.06 6.76 6.47 6.18 5.88 5.59 5.29 5];  % element chords [m]: lower blade tip (7 m) -> root (14 m), then upper blade root (10 m) -> tip (5 m)
height1 = -[42.1 39.62 37.15 34.67 32.19 29.72 27.24 24.76 22.29 19.81 17.34 14.86 12.38 9.91 7.43 4.95 2.48 0];  % vertical positions of the lower-blade stations [m] (negative = below the root)
height2 = [0 5.09 10.19 15.28 20.38 25.47 30.56 35.66 40.75 45.85 50.94 56.04 61.13 66.22 71.32 76.41 81.51 86.6];  % vertical positions of the upper-blade stations [m]
height = [height1 height2];

height_section = abs(height(1:end-1) - height(2:end));  % height of each section [m]
chord_section = (chord(1:end-1) + chord(2:end))/2;  % mean chord of each section [m]

solidity = 2*(chord_section*height_section')/A;  % X-Rotor solidity [-] (PoF 2024 Table I lists 0.17)

% Script to identify peak thrust height location in X-Rotor


%% Load cactus
load cactus
load colour

%% Identifying the chord of the H-Rotor to match the thrust of the X-Rotor at U = 12, TSR = 4
path = 'H_rotor_full/H_rotor_cactus_sims/';
file_count = length(dir([path, '/*.csv']));
chord = 4:0.5:8;  % chords of the CACTUS H-Rotor sweep [m]
for i = 1:length(chord)
    data = readmatrix(sprintf(append(path,'hvawt_U12_TSR40_chord_%g_RevData.csv'), chord(i)));
    CP_h(i) = data(end,2);  % C_P of the last revolution [-]
    CT_h(i) = data(end,5);  % C_T (streamwise force coefficient) of the last revolution [-]
end

%% To find the exact chord value of the H-rotor to match thrust of X-Rotor
% Interpolate chord as a function of C_T (CACTUS H-Rotor sweep) at the X-Rotor C_T to get the equivalent chord.
CT_x = cactus(2,5).CT;  % X-Rotor C_T at lambda = 4, beta = 0 (cactus(2,5))
slope = griddedInterpolant(CT_h, chord);
chord_h = slope(CT_x);  % equivalent H-Rotor chord [m]

%% Plot figure chord to thrust relation
path_name = "../../Publications/Journals/Wake recovery of X-Rotor with lower blade pitch/figures/";
% H-Rotor solidity as defined in PoF 2024 Sec. II B: sigma_H = N c_H / D (here N = 2). For reference,
% 2*4.61/122.55 = 0.075; the author confirms the code value is correct as it is. PoF 2024 Table I lists sigma = 0.05 for the H-Rotor.
% solidity_hrotor = 2*chord/D_h; 

% solidity_marker = 2*chord_h/D_h;
chord_hrotor_figure = figure();
plot(chord, CT_h, 'DisplayName', 'H-Rotor $C_T$')
hold on
plot(chord_h, CT_x, 'p', 'MarkerSize', 8, 'MarkerFaceColor','red', 'DisplayName', sprintf('X-Rotor $C_T$ = %.2g', CT_x))
txt = {sprintf('$c_H$ = %.3g m', chord_h)};
text(chord_h + 0.2, CT_x, 0, txt, 'FontSize', 12, 'interpreter', 'latex')
xlabel('$c$ [m]', 'Interpreter', 'latex')
ylabel('$C_T$ [-]', 'Interpreter', 'latex')
legend('location', 'northwest', 'Interpreter', 'latex')
saveas(chord_hrotor_figure, sprintf(append(path_name,'Chord_thrust_relation.eps')), 'epsc');

%% Calculating properties of equivalent H-Rotor

% height = AR*diameter
% height * diameter = A
% A = diameter*diameter*AR
% Equivalent H-Rotor dimensions: A = D H = AR D^2 -> D = sqrt(A/AR), H = AR D.
D_h = sqrt(A/AR);  % H-Rotor diameter [m]
H_h = AR*D_h;  % H-Rotor height [m]

%solidity = N*chord*height/A
chord_h = round(chord_h, 2);


