% history_of_vawts.m - draft/mock-up for a 'history of VAWTs' timeline figure for the PhD thesis (A. Giri Ajay,
% TU Delft, 2026): one troposkien-like (catenary) glyph per turbine at (year, rated power), coloured by continent.
% NOTE: the years, powers and continents are placeholder SAMPLE data (as stated below), not a historical data
% set. No inputs; nothing is saved.
% MATLAB script to visualize historical VAWT development using custom shapes

% Sample data (Replace with actual data if available)
years = [1975, 1980, 1985, 1990, 1995, 2005, 2010, 2015, 2020];
power = [50, 100, 500, 1000, 200, 150, 300, 700, 1200];  % rated power [kW] (sample values)
continent = [1, 1, 1, 2, 2, 2, 3, 3, 2]; % 1: North America, 2: Europe, 3: Asia

% Define colours for each continent
colors = [0.6 0 0; 0 0 1; 0 0.5 0]; % Red, Blue, Green
labels = {'North America', 'Europe', 'Asia'};

% Create figure
figure; hold on;

% Loop through data points to plot Troposkien-like shapes
for i = 1:length(years)
    c = colors(continent(i), :); % Colour based on continent
    x = years(i);
    y = power(i);
    
    % Define Troposkien-like shape using a catenary curve
    t = linspace(-1, 1, 100); % Parameter for the curve
    a = y / 3; % Scaling factor for height  % glyph depth proportional to the power value
    x_shape = x + 1.5 * t; % Horizontal spread
    y_shape = y - a * cosh(t); % Catenary-like shape  % glyph y-coordinates: y - a*cosh(t), with t in [-1, 1]

    % Plot the shape
    plot(x_shape, y_shape, 'Color', c, 'LineWidth', 2);
end

% Formatting
xlabel('Year');
ylabel('Power (kW)');
title('Historical Development of VAWTs');
legend(labels, 'Location', 'NorthWest');
grid on;
hold off;
