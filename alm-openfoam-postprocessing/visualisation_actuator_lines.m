% visualisation_actuator_lines.m - debugging script: plot the actuator-line element positions written by turbinesFoam
% at every output time, and compare them with the expected span direction of a coned blade rotated by a fixed
% azimuth increment. Not linked to a publication (debug script); possibly related to the
% cone-angle modification of turbinesFoam described in PoF 2024 Appendix A.2, not confirmed.
% Reads  O:/ALM-OpenFOAM/Adhyanth_cases/debug_cases/debug_case_X_top_half/postProcessing/actuatorLineElements/0/
%        turbine.blade1.element<e>.csv (columns 1 time [s], 2 root_dist, 3-5 element x, y, z [m]); alternative
%        debug cases (bottom half, H-Rotor) are commented out.
% NOTE: hard-coded absolute path; file_count counts all csv files in the folder (assumed one blade only).
%% Script to visualise the actuator lines - TurbinesFOAM
clear all

%% Initiate path to the output parameters of the blade elements

% path_bottom = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/debug_cases/debug_case_X_bottom_half/postProcessing/actuatorLineElements/0/');  

path_top = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/debug_cases/debug_case_X_top_half/postProcessing/actuatorLineElements/0/');

% path_h = sprintf('O:/ALM-OpenFOAM/Adhyanth_cases/debug_cases/debug_case_H_rotor/postProcessing/actuatorLineElements/0/'); 

%% This counts the amount of blade elements to read in a for-loop

% file_count = length(dir([path_bottom, '/*.csv']));

file_count = length(dir([path_top, '/*.csv']));  % number of element files (one per element)

% file_count = length(dir([path_h, '/*.csv']));
%% Calculating the cl and cd for each element in the blade to estimate blade forces
for i = 1:file_count
    % i = 1;

    % filename = sprintf(append(path_bottom,'turbine.blade1.element%g.csv'), i-1);

    filename = sprintf(append(path_top,'turbine.blade1.element%g.csv'), i-1);
    
    % filename = sprintf(append(path_h,'turbine.blade1.element%g.csv'), i-1);
    %Reading the data from the postProcess files of turbinesfoam
    data = readmatrix(filename);  
    time = data(:,1);
    root_dist(i,:) = data(:,2);  % [n_el x n_t] root distance of each element
    x_coord(i,:) = data(:,3);  % [n_el x n_t] element x coordinate [m]
    y_coord(i,:) = data(:,4);  % [n_el x n_t] element y coordinate [m]
    z_coord(i,:) = data(:,5);  % [n_el x n_t] element z coordinate [m]
end

%% Plotting the lines in the domain
for t = 1:length(time)
    plot3(x_coord(:,t), y_coord(:,t), z_coord(:,t), 'DisplayName',sprintf('%g s',time(t)));
    hold on
    legend()
end

%% Span direction as indicated by ALM method
% Expected span direction of a blade coned by 'angle' from the vertical (top blade +30 deg, bottom -50 deg),
% rotated about the vertical axis by 'azimuth' per output time; plotted as 50 m long dashed vectors.
angle = 30; %top blade
% angle = -50; %bottom blade

azimuth = 0.03456; %radians  % azimuth increment per output step [rad]

spanDir = [0; sind(angle); cosd(angle)];  % unit span vector [x; y; z] at azimuth 0
rotate = [...  % rotation matrix about the z (vertical) axis
    cos(azimuth) -sin(azimuth) 0;
    sin(azimuth) cos(azimuth) 0;
    0 0 1];

for j = 1:length(time)
    spanDir = rotate*spanDir;
    
    X = [0 spanDir(1)]*50;
    Y = [0 spanDir(2)]*50;
    Z = [0 spanDir(3)]*50;
    
    plot3(X, Y, Z, '--', 'DisplayName', sprintf('Vector at %g', time(j)))
end
