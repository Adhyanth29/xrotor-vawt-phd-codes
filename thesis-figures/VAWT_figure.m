% VAWT_figure.m - schematic figures for the PhD thesis (A. Giri Ajay, TU Delft, 2026), literature-review chapter:
%   1) figures/3DVAWT.png   : 3-bladed H-VAWT drawn as a 3D actuator cylinder with coordinate axes X (streamwise),
%                            Y (lateral), Z (vertical), azimuth theta, radius R and idealised normal loads Q_N;
%   2) figures/VAWT_2DAC.png: top view of a 2D actuator-cylinder section with the same annotations;
%      (1) and (2) appear to be the basis of thesis Fig. 'fig:sotw_3DVAWT' (Part1/Literature_review,
%      3DVAWT_triangle.png, composed outside this script);
%   3) figures/DS.eps       : sketch of a dynamic-stall lift hysteresis (unsteady vs static C_L), redrawn after
%                            Leishman's helicopter-aerodynamics book, using the curves stored in the two csv files;
%   4) figures/HAWTvsVAWT.eps: 3D H-VAWT with struts and tower (VAWT part of a HAWT vs VAWT illustration).
% Inputs: colour.mat and tud.mat (structs of colour definitions used for colour.* and tud.*), NACA0021.csv
% (aerofoil coordinates x/c, y/c), 'Unsteady polar.csv' and 'Steady polar.csv' (columns [alpha (deg), C_L]).
% Depends on create_HVAWT_3D.m. NOTE: the current create_HVAWT_3D.m overwrites its inputs with
% test values (D = 150, chord = 5, span = 150, ...) and plots with 'colour' inside the function; the newer
% create_HVAWT_3D_new.m (used by RunFlipBookFooter.m) does not. Either version is fine for the thesis figures (author-confirmed).
% All dimensions are non-dimensional drawing units (R = 1).
%% Script to make figures for thesis

clc; clear all; close all;


%% Load the colour stuff

load colour.mat  % struct of named RGB colours (e.g. colour.pastel_blue)
load tud.mat  % struct of TU Delft house colours (e.g. tud.raspberry)

%% Define blade parameters
% Drawing geometry (non-dimensional): rotor radius, blade height, 3 blades
radius = 1;      % Rotor radius
height = 2;      % Blade height
numBlades = 3;   % Number of blades
theta = linspace(0, 2*pi, numBlades+1); % Blade positions
theta(end) = []; % Remove last repeated value
D = 2*radius;

%% Create figure
% --- Figure 1: 3D actuator-cylinder schematic ---
VAWT_3D = figure(Position=[100, 100, 900, 500]); 
tcl = tiledlayout(1,2, padding = 'tight', TileSpacing='tight');
nexttile(tcl)
hold on; grid off; axis off;
daspect([1 1 1])
% xlabel('X'); ylabel('Y'); zlabel('Z');
xticklabels([])
yticklabels([])
zticklabels([])

% Define coordinate axes
% Coordinate axes (X streamwise, Y lateral, Z vertical) and the azimuth reference vector
% (-cos 30, sin 30) (dashed). The theta arc drawn below runs from the +Y axis to this vector (60 deg, arrowhead
% at the vector), i.e. theta is measured from +Y towards -X (counter-clockwise seen from above)
quiver3(0,0,0,1.5,0,0,'k','LineWidth',1.5); % X-axis
text(1.5,0, 0, 'X', 'FontSize', 12, Interpreter='latex');
quiver3(0,0,0,0,1.5,0,'k','LineWidth',1.5); % Y-axis
text(0,1.5, 0, 'Y', 'FontSize', 12, Interpreter='latex');
quiver3(0,0,0,0,0,2.25,'k','LineWidth',1.5, 'AutoScale','off');   % Z-axis
text(0,0,2.4,'Z', 'FontSize', 12, Interpreter='latex');
quiver3(0,0,0,-0.88,0.5, 0, 'k--','LineWidth',1) %Quiver for the azimuth
quiver3(0,0,height,-0.88,0.5, 0, 'k--','LineWidth',1) %Quiver for the azimuth

% Draw rotor circular paths
% Circular blade paths at the bottom (dashed) and top (solid) of the rotor
thetaCircle = linspace(0, 2*pi, 100);
Xcircle = radius * cos(thetaCircle);
Ycircle = radius * sin(thetaCircle);
plot3(Xcircle, Ycircle, zeros(size(Xcircle)), 'k--', 'LineWidth', 1); % Bottom path
plot3(Xcircle, Ycircle, height * ones(size(Xcircle)), 'k', 'LineWidth', 1); % Top path
% plot3(2*radius*ones(size(Xcircle)), zeros(size(Xcircle)), height*ones(size(Xcircle)), 'k', 'LineWidth', 1); 


%Plot the airfoils
airfoil = 'NACA0021.csv';
% Blade outlines at azimuth 60 deg (arguments: tower height 0, tower diameter 0, D, azimuth, aerofoil file,
% chord 0.5, span = height, pitch 0); blade surfaces and section outlines are shifted up by 1.5 units
geom = create_HVAWT_3D(0, 0, D, 60, airfoil, .5, height, 0); %Assuming struts will be equally spaced along the blade span

%plot the blades
surf(geom.blade1.x,geom.blade1.y,geom.blade1.z + 1.5,'FaceColor', colour.pastel_light_blue, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.blade2.x,geom.blade2.y,geom.blade2.z + 1.5,'FaceColor', colour.pastel_light_blue, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.blade3.x,geom.blade3.y,geom.blade3.z + 1.5,'FaceColor', colour.pastel_light_blue, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)

%Plot the airfoils on top to highlight them
plot3(geom.blade1.x, geom.blade1.y, geom.blade1.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);
plot3(geom.blade2.x, geom.blade2.y, geom.blade2.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);
plot3(geom.blade3.x, geom.blade3.y, geom.blade3.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);

% Add rotational angle arrow
% Arc and arrowhead indicating the azimuth angle theta: arc between the dashed radius vector and the +Y axis
% (arc parameter 30 -> 90 deg counted from -X), arrowhead at the radius-vector end
thetaArrow = linspace(30, 90, 20); % Quarter-circle for angle
xTheta = -0.5 * cosd(thetaArrow);
yTheta = 0.5 * sind(thetaArrow);
plot3(xTheta, yTheta, zeros(size(xTheta)), 'k', 'LineWidth', 1.5);

%Plot arrow for the theta
theta_arrowhead = 30;
x_arrow(1) = -0.5 * cosd(theta_arrowhead);
y_arrow(1) = 0.5 * sind(theta_arrowhead);

x_arrow(2) = x_arrow(1);
y_arrow(2) = y_arrow(1) + 0.1;
plot3(x_arrow, y_arrow, zeros(size(x_arrow)), 'k', 'LineWidth', 1.5);

x_arrow(2) = x_arrow(1) + 0.1;
y_arrow(2) = y_arrow(1);
plot3(x_arrow, y_arrow, zeros(size(x_arrow)), 'k', 'LineWidth', 1.5);
text(-0.3, 0.6, 0, '$\theta$', 'FontSize', 12, Interpreter='latex');
text(-0.6, 0, 0, '$R$', 'FontSize', 12, Interpreter='latex');

% Set view
view(-20, 35);

% Draw the forces
% Idealised normal-load arrows Q_N on the cylinder (20 azimuths): radial vectors of length 0.2 R starting on
% the circle, pointing outwards in the upwind half (X < 0) and inwards in the downwind half (X > 0)
theta_force = linspace(0, 360, 20); 
x_force_start =  -radius * cosd(theta_force);
y_force_start = radius * sind(theta_force);

x_force_end = -0.2*radius * cosd(theta_force);
y_force_end = 0.2*radius * sind(theta_force);

%To make the forces inwards in the downwind half
x_force_end(x_force_start > 0) = -x_force_end(x_force_start > 0);
y_force_end(x_force_start > 0) = -y_force_end(x_force_start > 0);

quiver3(x_force_start,y_force_start, zeros(size(theta_force)), x_force_end, y_force_end, zeros(size(theta_force)), 'color', tud.raspberry, 'LineStyle', '--', 'LineWidth',1, 'ShowArrowHead','on', AutoScale='off') %Quiver for the forces
quiver3(x_force_start,y_force_start, height*ones(size(theta_force)), x_force_end, y_force_end, zeros(size(theta_force)), 'color', tud.raspberry, 'LineWidth',1, 'ShowArrowHead','on', AutoScale='off') %Quiver for the forces

% exportgraphics(VAWT_3D, sprintf(append('figures/3DVAWT.pdf')), 'Resolution', 800);

% --- Figure 2: top view of a 2D actuator-cylinder slice (same elements, blade pitch 5 deg) ---
%% Now to show the 2D VAWT with forcefield

% Create figure
% nexttile(tcl)
VAWT_2DAC = figure();
hold on; grid off; axis off;
daspect([1 1 1])
% xlabel('X'); ylabel('Y'); zlabel('Z');
xticklabels([])
yticklabels([])
zticklabels([])

%Plot the airfoils
airfoil = 'NACA0021.csv';
geom = create_HVAWT_3D(0, 0, D, 60, airfoil, .5, height, 5); %Assuming struts will be equally spaced along the blade span

% Define coordinate axes
quiver3(0,0,0,1.5,0,0,'k','LineWidth',1); % X-axis
text(1.2,0.2, 0, 'X', 'FontSize', 12, Interpreter='latex');
quiver3(0,0,0,0,1.5,0,'k','LineWidth',1); % Y-axis
text(0,1.5, 0, 'Y', 'FontSize', 12, Interpreter='latex');
quiver3(0,0,0,-0.88,0.5, 0, 'k--','LineWidth',1) %Quiver for the azimuth

% Draw rotor circular paths
thetaCircle = linspace(0, 2*pi, 100);
Xcircle = radius * cos(thetaCircle);
Ycircle = radius * sin(thetaCircle);
plot3(Xcircle, Ycircle, zeros(size(Xcircle)), 'k', 'LineWidth', 1); % Bottom path


%Plot the airfoils on top to highlight them
plot3(geom.blade1.x, geom.blade1.y, geom.blade1.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 1.5);
plot3(geom.blade2.x, geom.blade2.y, geom.blade2.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 1.5);
plot3(geom.blade3.x, geom.blade3.y, geom.blade3.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 1.5);

% Add rotational angle arrow
thetaArrow = linspace(30, 90, 20); % Quarter-circle for angle
xTheta = -radius/2 * cosd(thetaArrow);
yTheta = radius/2 * sind(thetaArrow);
plot3(xTheta, yTheta, zeros(size(xTheta)), 'k', 'LineWidth', 1);

%Plot arrow for the theta
theta_arrowhead = 30;
x_arrow(1) = -radius/2 * cosd(theta_arrowhead);
y_arrow(1) = radius/2 * sind(theta_arrowhead);

x_arrow(2) = x_arrow(1);
y_arrow(2) = y_arrow(1) + 0.1;
plot3(x_arrow, y_arrow, zeros(size(x_arrow)), 'k', 'LineWidth', 1);

x_arrow(2) = x_arrow(1) + 0.1;
y_arrow(2) = y_arrow(1);
plot3(x_arrow, y_arrow, zeros(size(x_arrow)), 'k', 'LineWidth', 1);
text(-0.3, 0.6, 0, '$\theta$', 'FontSize', 12, Interpreter='latex');
text(-0.6, 0, 0, '$R$', 'FontSize', 12, Interpreter='latex');


% Draw the forces
theta_force = linspace(0, 360, 20); 
x_force_start =  -radius * cosd(theta_force);
y_force_start = radius * sind(theta_force);

x_force_end = -0.3*radius * cosd(theta_force);
y_force_end = 0.3*radius * sind(theta_force);

%To make the forces inwards in the downwind half
x_force_end(x_force_start > 0) = -x_force_end(x_force_start > 0);
y_force_end(x_force_start > 0) = -y_force_end(x_force_start > 0);

quiver3(x_force_start,y_force_start, zeros(size(theta_force)), x_force_end, y_force_end, zeros(size(theta_force)), 'color', tud.raspberry, 'LineWidth',1, 'ShowArrowHead','on', AutoScale='off') %Quiver for the forces

% %Draw the vectors for Vrel, alpha, and pitch
% quiver3(-1.85, -0.55, 0, 0.95, 0.95, 0,'k','LineWidth',2, AutoScale='on', ShowArrowHead='on'); % Vrel
% quiver3(2*xTheta(1), 2*yTheta(1), 0, -0.65, -1.5, 0,'k','LineWidth',1, AutoScale='on', ShowArrowHead='off');
% angle = linspace(0, -37, 20);
% xalpha = -1.85* cosd(angle);
% yalpha =  0.5* sind(angle)-0.55;
% plot3(xalpha, yalpha, zeros(size(xalpha)), 'k', 'LineWidth', 1);


% Set view
view(0, 90);
% Export Figure 1 (exported here, after Figure 2 was built)
%% Export the plot
exportgraphics(VAWT_3D, sprintf(append('figures/3DVAWT.png')), 'Resolution', 800);

%% Export the plot - 2DAC
text(-0.5,1.2, 0, '$Q_N$', 'FontSize', 12, Interpreter='latex');
exportgraphics(VAWT_2DAC, sprintf(append('figures/VAWT_2DAC.png')), 'Resolution', 800);

% --- Figure 3: dynamic-stall hysteresis sketch (axis tick labels removed; schematic only) ---
%% Replicating plot from Leishman book on Helicopter aerodynamics

% Synthetic angle of attack values
alpha = linspace(0, 30, 50); % Angle of attack  % not used below

unsteady = readmatrix('Unsteady polar.csv');
static = readmatrix('Steady polar.csv');

% Plotting
DynamicStallFigure = figure(Position=[100, 100, 600, 300], Renderer="painters");
hold on;

% Plot curves
plot(unsteady(:,1), unsteady(:,2), 'LineWidth', 1.5, Color=tud.raspberry); % Unsteady - solid black
plot(static(:,1), static(:,2), 'o-', 'LineWidth', 1.2, 'MarkerSize', 2.5, ...
    'MarkerFaceColor', 'w', Color=colour.pastel_blue);                     % Static - black circles

% Labels
xlabel('Angle of attack \alpha (degrees)', 'FontSize', 12);
ylabel('Lift coefficient $C_L$', 'FontSize', 12, 'Interpreter','latex');

% Axis limits
xlim([0 25]);
ylim([0 2]);
xticklabels([]);
yticklabels([]);

% Legend
legend('Unsteady', 'Static', 'Location', 'northwest');

% % Add arrows and numbers (approximate)
% text(11, 1.3, '1', 'FontSize', 10);
% text(15, 1.75, '2', 'FontSize', 10);
% text(18, 1.92, '3', 'FontSize', 10);
% text(19.7, 1.1, '4', 'FontSize', 10);
% text(5.2, 0.4, '5', 'FontSize', 10);

% Style
set(gca, 'Box', 'on', 'FontSize', 11);

% title('Lift coefficient vs. Angle of Attack');

exportgraphics(DynamicStallFigure, sprintf(append('figures/DS.eps')), 'ContentType', 'vector');


% --- Figure 4: 3D H-VAWT with tower and struts (tower top at height + 0.25, tower diameter 0.15,
% chord 0.3), rotation arrow above the rotor ---
%% HAWT vs VAWT

HAWT_vs_VAWT = figure(); 
% tcl = tiledlayout(1,2, padding = 'tight', TileSpacing='tight');
%HAWT
% nexttile(tcl)
% Parameters

%VAWT
% nexttile(tcl)
hold on; grid off; axis off;
daspect([1 1 1])
% xlabel('X'); ylabel('Y'); zlabel('Z');
xticklabels([])
yticklabels([])
zticklabels([])

% Define coordinate axes
% quiver3(0,0,0,1.5,0,0,'k','LineWidth',1.5); % X-axis
% text(1.5,0, 0, 'X', 'FontSize', 12, Interpreter='latex');
% quiver3(0,0,0,0,1.5,0,'k','LineWidth',1.5); % Y-axis
% text(0,1.5, 0, 'Y', 'FontSize', 12, Interpreter='latex');
quiver3(0,0,0.5,0,0,2.25,'k--','LineWidth',1.5, 'AutoScale','off', 'ShowArrowHead','off');   % Z-axis
% text(0,0,2.4,'Z', 'FontSize', 12, Interpreter='latex');
% quiver3(0,0,height/3,-0.88,0.5, 0, 'k--','LineWidth',1) %Quive³r for the azimuth
% quiver3(0,0,2*height/3,-0.88,0.5, 0, 'k--','LineWidth',1) %Quiver for the azimuth

% Draw rotor circular paths
thetaCircle = linspace(0, 2*pi, 100);
Xcircle = radius * cos(thetaCircle);
Ycircle = radius * sin(thetaCircle);
% plot3(Xcircle, Ycircle, zeros(size(Xcircle)), 'k--', 'LineWidth', 1); % Bottom path
% plot3(Xcircle, Ycircle, height * ones(size(Xcircle)), 'k', 'LineWidth', 1); % Top path
% % plot3(2*radius*ones(size(Xcircle)), zeros(size(Xcircle)), height*ones(size(Xcircle)), 'k', 'LineWidth', 1); 


%Plot the airfoils
airfoil = 'NACA0021.csv';
geom = create_HVAWT_3D(height+0.25, 0.15, D, 60, airfoil, .3, height, 0); %Assuming struts will be equally spaced along the blade span

%plot the blades
surf(geom.blade1.x,geom.blade1.y,geom.blade1.z,'FaceColor', colour.black, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.blade2.x,geom.blade2.y,geom.blade2.z,'FaceColor', colour.black, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.blade3.x,geom.blade3.y,geom.blade3.z,'FaceColor', colour.black, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.strut1.x,geom.strut1.y,geom.strut1.z,'FaceColor', colour.grey, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.strut2.x,geom.strut2.y,geom.strut2.z,'FaceColor', colour.grey, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.strut3.x,geom.strut3.y,geom.strut3.z,'FaceColor', colour.grey, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.strut4.x,geom.strut4.y,geom.strut4.z,'FaceColor', colour.grey, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.strut5.x,geom.strut5.y,geom.strut5.z,'FaceColor', colour.grey, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.strut6.x,geom.strut6.y,geom.strut6.z,'FaceColor', colour.grey, 'FaceAlpha', 0.65, 'LineWidth', 1, 'EdgeAlpha',0)
surf(geom.tower.x,geom.tower.y,geom.tower.z,'FaceColor', colour.grey, 'FaceAlpha', 0.85, 'LineWidth', 1, 'EdgeAlpha',0)

% %Plot the airfoils on top to highlight them
% plot3(geom.blade1.x, geom.blade1.y, geom.blade1.z, 'color', colour.pastel_blue, 'LineWidth', 2);
% plot3(geom.blade2.x, geom.blade2.y, geom.blade2.z, 'color', colour.pastel_blue, 'LineWidth', 2);
% plot3(geom.blade3.x, geom.blade3.y, geom.blade3.z, 'color', colour.pastel_blue, 'LineWidth', 2);

% Add rotational angle arrow
thetaArrow = linspace(0, 240, 20); % Quarter-circle for angle
xTheta = -0.5 * cosd(thetaArrow);
yTheta = 0.5 * sind(thetaArrow);
plot3(xTheta/4, yTheta/4, 2.5 + zeros(size(xTheta)), 'k', 'LineWidth', 1.5);

%Plot arrow for the theta
theta_arrowhead = 30;
x_arrow(1) = -0.5 * cosd(theta_arrowhead);
y_arrow(1) = 0.5 * sind(theta_arrowhead);

x_arrow(2) = x_arrow(1);
y_arrow(2) = y_arrow(1) + 0.3;
plot3(x_arrow/4, y_arrow/4, 2.5 + zeros(size(x_arrow)), 'k', 'LineWidth', 1.5);

x_arrow(2) = x_arrow(1) + 0.3;
y_arrow(2) = y_arrow(1);
plot3(x_arrow/4, y_arrow/4, 2.5 + zeros(size(x_arrow)), 'k', 'LineWidth', 1.5);
% text(-0.3, 0.6, 0, '$\theta$', 'FontSize', 12, Interpreter='latex');
% text(-0.6, 0, 0, '$R$', 'FontSize', 12, Interpreter='latex');

% Set view
view(-20, 35);

% Draw the forces
theta_force = linspace(0, 360, 20); 
x_force_start =  -radius * cosd(theta_force);
y_force_start = radius * sind(theta_force);

x_force_end = -0.2*radius * cosd(theta_force);
y_force_end = 0.2*radius * sind(theta_force);

%To make the forces inwards in the downwind half
x_force_end(x_force_start > 0) = -x_force_end(x_force_start > 0);
y_force_end(x_force_start > 0) = -y_force_end(x_force_start > 0);

% quiver3(x_force_start,y_force_start, zeros(size(theta_force)), x_force_end, y_force_end, zeros(size(theta_force)), 'color', tud.raspberry, 'LineStyle', '--', 'LineWidth',1, 'ShowArrowHead','on', AutoScale='off') %Quiver for the forces
% quiver3(x_force_start,y_force_start, height*ones(size(theta_force)), x_force_end, y_force_end, zeros(size(theta_force)), 'color', tud.raspberry, 'LineWidth',1, 'ShowArrowHead','on', AutoScale='off') %Quiver for the forces
exportgraphics(HAWT_vs_VAWT, sprintf(append('figures/HAWTvsVAWT.eps')), 'ContentType', 'vector');