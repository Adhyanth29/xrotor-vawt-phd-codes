% create_HVAWT_3D.m - geometry generator for drawing a 3-bladed H-type VAWT (blades, struts, tower) in 3D, used for the
% schematic figures of the PhD thesis (A. Giri Ajay, TU Delft, 2026). Used by VAWT_figure.m.
%
% Signature: geom = create_HVAWT_3D(tower_height, tower_diameter, rotor_diameter, azimuth, airfoil, chord, span, blade_pitch)
% Inputs (any consistent length unit; drawing units in the thesis scripts):
%   tower_height   height of the tower top; blades span from tower_height - 3*span/4 to tower_height + span/4
%   tower_diameter tower diameter (cylinder drawn from z = 0 to tower_height)
%   rotor_diameter rotor diameter D (blades placed at radius D/2)
%   azimuth        rotor azimuth [deg] of blade 1; blades k = 1..3 sit at angle (azimuth - [0 120 240]) measured
%                  from +Y towards +X, i.e. at (x, y) = D/2 (sin(azimuth - angle_k), cos(azimuth - angle_k))
%   airfoil        aerofoil coordinate file (csv, columns x/c, y/c), e.g. 'NACA0021.csv'
%   chord          blade chord (struts use chord/2)
%   span           blade span (height)
%   blade_pitch    blade pitch angle [deg] added to the section orientation
% Output geom (struct): geom.tower.{x,y,z} (surface from cylinder()), geom.blade1..3.{x,y,z} (N x 2 arrays:
%   section outline at the bottom and top of the blade, usable with surf/plot3), geom.strut1..6.{x,y,z}
%   (struts 1-3 at z = tower_height, i.e. 3/4 span from the blade bottom; struts 4-6 at tower_height - span/2,
%   i.e. 1/4 span; each strut runs radially from the axis to D/2).
% NOTE: the existing description below mentions a 2-bladed rotor with 4 struts; the code builds 3 blades and
% 6 struts.
% NOTE: the struts are rotated by (-120, 0, 120) - azimuth, whereas the blades sit at azimuth - (0, 120, 240);
% struts and blades therefore line up only when azimuth is a multiple of 60 deg (e.g. the 60 deg used in
% VAWT_figure.m).
% NOTE: the 'Test variables' block overwrites ALL inputs with test values, so the arguments passed by the
% caller are ignored as written; the 'Plotting to check the adjustments' block uses 'colour', which is not
% defined inside this function. In this version the section orientation does not depend on 'azimuth' (blade
% positions do). create_HVAWT_3D_new.m has both blocks commented out and an azimuth-dependent orientation.
%% Function to plot a H-VAWT in 3D space - visualisation

function geom = create_HVAWT_3D(tower_height, tower_diameter, rotor_diameter, azimuth, airfoil, chord, span, blade_pitch) %Assuming struts will be equally spaced along the blade span
%Output 'geom' contains data structures with information about the 'tower',
%'blade', and 'strut' geometry. This is specifically for a 2 bladed rotor
%case with 4 struts kept at 1/4th and 3/4th span height respectively.

%Function also outputs the rotor geometry at any azimuth
%% %Test variables
tower_height = 80;
tower_diameter = 5;
rotor_diameter = 150;
azimuth = 0;
airfoil = 'NACA0021.csv';
chord = 5;
span = 150;
blade_pitch = 0;

% Angular offsets of the three blades [deg]
blade_angles = [0, 120, 240];
%% Generating the tower

% Tower: unit cylinder scaled to the tower radius and height
[X, Y, Z] = cylinder(tower_diameter/2); %Creates a cylinder
Z = Z*tower_height; %Modifying the tower height as the function doesn't have an input.


%Assign to geometry data structure
geom.tower.x = X;
geom.tower.y = Y;
geom.tower.z = Z;


%% Generating the blades

%Reading the airfoil coordinates
% Aerofoil outline scaled by the chord
data = readmatrix(airfoil);
x_coord = data(:,1).*chord;
y_coord = data(:,2).*chord;

%Blade 1

%Adjusting for pitch, azimuth and make the blades turn to have better view. ChordMount at
%0.5
% Section orientation: rotate the outline about the mid-chord (chord mount at 0.5 c) by
% rotate = -120/0/120 + blade_pitch [deg] for blades 1/2/3 (independent of azimuth in this version)
rotate = -120 + blade_pitch; 
x_adjusted = (x_coord-chord/2)*cosd(rotate) - (y_coord)*sind(rotate); 
y_adjusted = (x_coord-chord/2)*sind(rotate) + (y_coord)*cosd(rotate);

%Including the span of the blade
z_bottom = zeros(length(x_adjusted),1); 
z_top =  z_bottom + span;

%Displacing the blade based on diameter
% Place the blade at radius D/2 and its azimuthal position; extrude from bottom to top
x_blade = [x_adjusted x_adjusted] + rotor_diameter/2*sind(-blade_angles(1) + azimuth);
y_blade = [y_adjusted y_adjusted] + rotor_diameter/2*cosd(-blade_angles(1) + azimuth);
z_blade = [z_bottom z_top] + tower_height - 3*span/4;

%Store this to geometry data structure
geom.blade1.x = x_blade;
geom.blade1.y = y_blade;
geom.blade1.z = z_blade;



%Blade 2

rotate = 0 + blade_pitch; 
x_adjusted = (x_coord-chord/2)*cosd(rotate) - (y_coord)*sind(rotate); 
y_adjusted = (x_coord-chord/2)*sind(rotate) + (y_coord)*cosd(rotate);

z_bottom = zeros(length(x_adjusted),1); 
z_top =  z_bottom + span;

x_blade = [x_adjusted x_adjusted] + rotor_diameter/2*sind(-blade_angles(2) + azimuth);
y_blade = [y_adjusted y_adjusted] + rotor_diameter/2*cosd(-blade_angles(2) + azimuth);
z_blade = [z_bottom z_top] + tower_height - 3*span/4;

%Store this to geometry data structure
geom.blade2.x = x_blade;
geom.blade2.y = y_blade;
geom.blade2.z = z_blade;


%Blade 3

rotate = 120 + blade_pitch; 
x_adjusted = (x_coord-chord/2)*cosd(rotate) - (y_coord)*sind(rotate); 
y_adjusted = (x_coord-chord/2)*sind(rotate) + (y_coord)*cosd(rotate);

z_bottom = zeros(length(x_adjusted),1); 
z_top =  z_bottom + span;

x_blade = [x_adjusted x_adjusted] + rotor_diameter/2*sind(-blade_angles(3) + azimuth);
y_blade = [y_adjusted y_adjusted] + rotor_diameter/2*cosd(-blade_angles(3) + azimuth);
z_blade = [z_bottom z_top] + tower_height - 3*span/4;

%Store this to geometry data structure
geom.blade3.x = x_blade;
geom.blade3.y = y_blade;
geom.blade3.z = z_blade;

%% Plotting to check the adjustments
figure()
hold on
daspect([1 1 1])
%Plot the airfoils on top to highlight them
plot3(geom.blade1.x + 1640, geom.blade1.y + 490, geom.blade1.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);
plot3(geom.blade2.x + 1640, geom.blade2.y + 490, geom.blade2.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);
plot3(geom.blade3.x + 1640, geom.blade3.y + 490, geom.blade3.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);

%% Generating struts

%Struts to be displaced in height by quarter span from the center

%Reading the airfoil coordinates
% --- Struts: half-chord aerofoil section, extruded radially from the axis (y = 0) to D/2, then
% rotated about the vertical axis by 'rotate' [deg] ---
data = readmatrix(airfoil);
x_coord = data(:,1).*chord/2;
y_coord = data(:,2).*chord/2;

x_adjusted = (x_coord-chord/4); 
z_adjusted = y_coord;

x_strut = [x_adjusted x_adjusted];
z_strut = [z_adjusted z_adjusted];

y_s_bottom = zeros(length(x_adjusted),1); 
y_s_top = y_s_bottom + rotor_diameter/2;
y_strut = [y_s_bottom y_s_top];


% %Rotating the strut from blade perspective to the strut perspective
% (about y-axis)
%Strut 1
rotate = -120 -azimuth;
geom.strut1.x = x_strut*cosd(rotate) + y_strut*sind(rotate);
geom.strut1.y = y_strut*cosd(rotate) - x_strut*sind(rotate);
geom.strut1.z = z_strut + tower_height; %Adjusting the height such that it is at the 3/4th of the blade span

%Strut 2  
rotate = - azimuth; %Opposite of Strut 1
geom.strut2.x = x_strut*cosd(rotate) + y_strut*sind(rotate);
geom.strut2.y = y_strut*cosd(rotate) - x_strut*sind(rotate);
geom.strut2.z = geom.strut1.z;

%Strut 3  
rotate = 120 - azimuth; %Opposite of Strut 1
geom.strut3.x = x_strut*cosd(rotate) + y_strut*sind(rotate);
geom.strut3.y = y_strut*cosd(rotate) - x_strut*sind(rotate);
geom.strut3.z = geom.strut1.z;

%Strut 4                 %Strut 1 displaced by span/2 to be at 3/4th span
geom.strut4.x = geom.strut1.x;
geom.strut4.y = geom.strut1.y;
geom.strut4.z = geom.strut1.z - span/2;

%Strut 5                                %Opposite of Strut 2
geom.strut5.x = geom.strut2.x;
geom.strut5.y = geom.strut2.y;
geom.strut5.z = geom.strut2.z - span/2;

%Strut 6                                %Opposite of Strut 3
geom.strut6.x = geom.strut3.x;
geom.strut6.y = geom.strut3.y;
geom.strut6.z = geom.strut3.z - span/2;

%All these parameters are saved to the data structure 'geom' which is the
%output for this function

