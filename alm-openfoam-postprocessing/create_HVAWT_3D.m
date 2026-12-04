% create_HVAWT_3D.m - build 3D surface geometry (tower, three straight blades, struts) of an H-type VAWT for
% visualisation in wake/vorticity figures (e.g. PoF 2024 3D views in plotting_ALM_full_lower_pitched.m,
% plot_ALM_windfarm.m, thesis VAWT_figure.m). Purely graphical; not used in any computation.
% geom = create_HVAWT_3D(tower_height, tower_diameter, rotor_diameter, azimuth, airfoil, chord, span, blade_pitch)
%   tower_height   : tower height [m]; the rotor is placed so that the upper strut (3/4 span) is at the tower top,
%                    i.e. blades span z = tower_height - 3/4 span ... tower_height + 1/4 span
%   tower_diameter : tower diameter [m] (0 hides the tower)
%   rotor_diameter : rotor diameter D [m]
%   azimuth        : rotor azimuth [deg] at which the geometry is drawn
%   airfoil        : file with airfoil coordinates normalised by chord (column 1 x/c, column 2 y/c), read by readmatrix
%   chord          : blade chord [m];  span : blade length H [m];  blade_pitch : pitch offset beta [deg]
% Output geom: struct with fields tower, blade1..blade3, strut1..strut4, each with .x, .y, .z matrices [m] ready for
%   surf(geom.blade1.x, geom.blade1.y, geom.blade1.z). x, y horizontal (rotor axis at x = y = 0), z vertical.
% Blades are placed at blade_angles = 0/120/240 deg (x = R sin(azimuth - angle), y = R cos(azimuth - angle)), the
% airfoil rotated about mid-chord by a blade-specific angle plus pitch and azimuth. Only two strut pairs are built
% (struts 1-2 opposite each other at 3/4 span, struts 3-4 at 1/4 span), matching a two-bladed rotor; the in-code
% comment about '2 bladed' refers to that, although three blades are drawn (see create_HVAWT_3D_new.m for 3 struts per level).
%% Function to plot a H-VAWT in 3D space - visualisation

function geom = create_HVAWT_3D(tower_height, tower_diameter, rotor_diameter, azimuth, airfoil, chord, span, blade_pitch) %Assuming struts will be equally spaced along the blade span
%Output 'geom' contains data structures with information about the 'tower',
%'blade', and 'strut' geometry. This is specifically for a 2 bladed rotor
%case with 4 struts kept at 1/4th and 3/4th span height respectively.

%Function also outputs the rotor geometry at any azimuth
%% %Test variables
% tower_height = 80;
% tower_diameter = 5;
% rotor_diameter = 150;
% azimuth = 0;
% airfoil = 'NACA0018.xlsx';
% chord = 5;
% span = 150;
% blade_pitch = 0;

% Azimuthal positions of the three blades [deg].
blade_angles = [0, 120, 240];
%% Generating the tower

% Tower: unit-height cylinder scaled to tower_height.
[X, Y, Z] = cylinder(tower_diameter/2); %Creates a cylinder
Z = Z*tower_height; %Modifying the tower height as the function doesn't have an input.  % cylinder() returns unit height


%Assign to geometry data structure
geom.tower.x = X;
geom.tower.y = Y;
geom.tower.z = Z;


%% Generating the blades

%Reading the airfoil coordinates
data = readmatrix(airfoil);
% Airfoil section scaled by the chord [m].
x_coord = data(:,1).*chord;
y_coord = data(:,2).*chord;

%Blade 1

%Adjusting for pitch, azimuth and make the blades turn to have better view. ChordMount at
%0.5
% Rotate the section about mid-chord (x - c/2) by 'rotate' [deg] (blade offset + pitch + azimuth).
rotate = -120 + blade_pitch + azimuth; 
x_adjusted = (x_coord-chord/2)*cosd(rotate) - (y_coord)*sind(rotate); 
y_adjusted = (x_coord-chord/2)*sind(rotate) + (y_coord)*cosd(rotate);

%Including the span of the blade
z_bottom = zeros(length(x_adjusted),1); 
z_top =  z_bottom + span;

%Displacing the blade based on diameter
% Translate the section to the blade position on the circle of radius D/2 and extrude it over the span.
x_blade = [x_adjusted x_adjusted] + rotor_diameter/2*sind(-blade_angles(1) + azimuth);
y_blade = [y_adjusted y_adjusted] + rotor_diameter/2*cosd(-blade_angles(1) + azimuth);
z_blade = [z_bottom z_top] + tower_height - 3*span/4;  % blade z from tower_height - 3/4 span to tower_height + 1/4 span [m]

%Store this to geometry data structure
geom.blade1.x = x_blade;
geom.blade1.y = y_blade;
geom.blade1.z = z_blade;



%Blade 2

rotate = 0 + blade_pitch + azimuth; 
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

rotate = 120 + blade_pitch + azimuth; 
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

%% Generating struts

%Struts to be displaced in height by quarter span from the center

%Reading the airfoil coordinates
data = readmatrix(airfoil);
x_coord = data(:,1).*chord;
y_coord = data(:,2).*chord;

% Strut section: airfoil (chord = blade chord) lying in the horizontal plane, extruded radially from the axis
% to D/2, then rotated about the vertical axis to the rotor azimuth.
x_adjusted = (x_coord-chord/2); 
z_adjusted = y_coord;

x_strut = [x_adjusted x_adjusted];
z_strut = [z_adjusted z_adjusted];

y_s_bottom = zeros(length(x_adjusted),1); 
y_s_top = y_s_bottom + rotor_diameter/2;  % strut length = rotor radius [m]
y_strut = [y_s_bottom y_s_top];


% %Rotating the strut from blade perspective to the strut perspective
% (about y-axis)
%Strut 1
rotate = -azimuth;
geom.strut1.x = x_strut*cosd(rotate) + y_strut*sind(rotate);
geom.strut1.y = y_strut*cosd(rotate) - x_strut*sind(rotate);
geom.strut1.z = z_strut + tower_height; %Adjusting the height such that it is at the 3/4th of the blade span

%Strut 2                                %Opposite of Strut 1
geom.strut2.x = -geom.strut1.x;
geom.strut2.y = -geom.strut1.y;
geom.strut2.z = geom.strut1.z;

%Strut 3                 %Strut 1 displaced by span/2 to be at 3/4th span
geom.strut3.x = geom.strut1.x;
geom.strut3.y = geom.strut1.y;
geom.strut3.z = geom.strut1.z - span/2;

%Strut 4                                %Opposite of Strut 3
geom.strut4.x = geom.strut2.x;
geom.strut4.y = geom.strut2.y;
geom.strut4.z = geom.strut2.z - span/2;

%All these parameters are saved to the data structure 'geom' which is the
%output for this function