% create_vortex.m - draft for a decorative vortex sketch for the PhD thesis (A. Giri Ajay, TU Delft, 2026):
% draws two swirling patterns made of offset spiral lines on a black background.
% Local function create_vortex(center, color, num_lines, num_points): spiral r = 0..1 over two turns
% (theta = 0..4 pi) around 'center' (x, y), drawn num_lines times with offsets i*2*pi/num_lines in x and y,
% in RGB 'color' with num_points points per line.
% NOTE: as written this file does not run in MATLAB releases before R2024a, where a local function in a script must come after all script
% code, and 'color = colour.orange' needs a 'colour' struct (colour.mat) in the workspace. Draft only; no figure is saved.
center = [0,0];
color = colour.orange;
num_lines = 7;
num_points = 3;

%% Function to create a vortex pattern
function create_vortex(center, color, num_lines, num_points)
    theta = linspace(0, 4 * pi, num_points);
    r = linspace(0, 1, num_points);
    x = center(1) + r .* cos(theta);
    y = center(2) + r .* sin(theta);
    
    hold on;
    for i = 1:num_lines
        offset = i * 2 * pi / num_lines;
        plot(x + offset, y + offset, 'Color', color, 'LineWidth', 1, 'LineStyle', '-');
    end
    hold off;
end

% Create the figure
figure;
set(gca, 'Color', 'k');
axis off;
axis equal;

% Create two vortices
% Two vortices left and right of the origin, 50 lines of 100 points each
create_vortex([-1, 0], [0, 0, 0.5], 50, 100); % Dark blue vortex
create_vortex([1, 0], [1, 0.5, 0], 50, 100); % Orange vortex

% Display the plot
title('Swirling Vortex Patterns');
