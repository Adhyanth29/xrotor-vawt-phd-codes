% create_XROTOR_3D.m - builds simple 3D surface geometry (tower, cross-beam, four coned blades) of an X-Rotor at a
% given azimuth, for rendering with surf() in figures (ALM-folder copy; used for the full-scale X-Rotor 3D views
% in plotting_ALM_full_lower_pitched.m (PoF 2024 / thesis) and plot_ALM_windfarm.m). Purely visual: it does not
% plot anything itself (despite the 'H-VAWT' in the first comment it draws the X-Rotor) and is not used in any
% computation. Same as the WES 2025 copy except that the root clearance is fixed (clearance = 1 below) instead of an input.
% geom = create_XROTOR_3D(tower_height, tower_diameter, rotor_diameter, strut_length, azimuth, airfoil, ...
%                         chord_upper, chord_lower, chord_mount, span_upper, span_lower, blade_pitch, ...
%                         cone_upper, cone_lower)
%   (full-scale call: D = 150, strut_length = 50, 'NACA0018.xlsx', chord_upper = [10,5], chord_lower = [14,7],
%    chord_mount = [0.25,0.5], span_upper = 100, span_lower = 62.5, cone 30/50 deg)
%   tower_height   : height of the tower top = height of the cross-beam [same length unit as the rest, m here]
%   tower_diameter : tower diameter
%   rotor_diameter : tip diameter D (tips at radius D/2)
%   strut_length   : cross-beam length; blade roots sit at radius strut_length/2
%   azimuth        : rotor azimuth theta [deg]; rotation is counter-clockwise seen from above (+z)
%   airfoil        : file with airfoil coordinates x/c, y/c in columns 1-2 ('NACA0018.xlsx' for the picture; the
%                    real blades taper NACA0025 -> NACA0008, visually indistinguishable at figure scale)
%   chord_upper    : [root, tip] chord of the upper blades
%   chord_lower    : [root, tip] chord of the lower blades (chord_lower(1)/2 is also used as cross-beam chord)
%   chord_mount    : [root, tip] chordwise mounting (pitch-axis) position as fraction of chord x/c [-]
%   span_upper, span_lower : blade lengths along the span (full scale 100 and 62.5 in the callers here)
%   blade_pitch    : pitch offset applied to the UPPER blades only [deg] (lower blades are never pitched)
%   cone_upper, cone_lower : cone angles of the upper / lower blades from the vertical [deg] (30, 50)
% Output geom: struct with fields tower, blade1..blade4, strut1, strut2, each with x, y, z matrices for surf():
%   blade1 = upper and blade2 = lower blade on one side (at azimuth 0 along +y), blade3/blade4 = the opposite pair
%   (point-mirrored through the axis). Each blade is a ruled surface between the root section (column 1, radius
%   strut_length/2) and the tip section (column 2, radius D/2).
%   Heights are absolute (tower base at z = 0); the cross-beam is at z = tower_height.
% Note: the radial extent of each blade is fixed by strut_length and D, while its height is span*cos(cone); the
% two are only consistent if (D - strut_length)/2 = span*sin(cone).
%% Function to plot a H-VAWT in 3D space - visualisation

function geom = create_XROTOR_3D(tower_height, tower_diameter, rotor_diameter, strut_length, azimuth, airfoil, chord_upper, chord_lower, chord_mount, span_upper, span_lower, blade_pitch, cone_upper, cone_lower) %Assuming struts will be equally spaced along the blade span
%Output 'geom' contains data structures with information about the 'tower',
%'blade', and 'strut' geometry. This is specifically for the X-Rotor
%turbine, with one strut, 2 blades and 

%Function also outputs the rotor geometry at any azimuth

%%Test variables
% tower_height = 80;
% tower_diameter = 8;
% rotor_diameter = 150;
% airfoil = 'NACA0018.xlsx'; %Even if the actual airfoil profile is not this, the difference is too small to be observable
% chord_upper = [10,5];
% chord_lower = [14,7];
% chord_mount = [0.25, 0.5];
% span_upper = 100;
% span_lower = 62;
% cone_upper = 30;
% cone_lower = 50;
% blade_pitch = 0;
% strut_length = 50;
% 
% azimuth = 0;



%% Initiating element radius vector
% Vertical gap between upper- and lower-blade roots [same unit as the geometry], fixed here.
clearance = 1;
% Radii of the two blade sections drawn: root (strut_length/2) and tip (D/2).
el_radius = [strut_length/2 rotor_diameter/2];

%% Generating the tower

% Tower: unit cylinder scaled to the tower radius and height.
[X, Y, Z] = cylinder(tower_diameter/2); %Creates a cylinder
Z = Z*tower_height;                     %Modifying the tower height as the function doesn't have an input.

%Assign to geometry data structure
geom.tower.x = X;
geom.tower.y = Y;
geom.tower.z = Z;
%% Generating the blades

% Loop over the two sections (i = 1 root, i = 2 tip): scale the airfoil by the local chord, move the
% mounting point to the origin and rotate the section in the horizontal plane. At azimuth 0 the chord is
% parallel to x (leading edge towards -x).
for i = 1:length(chord_upper)
    %Reading the airfoil coordinates for upper blades
    data = readmatrix(airfoil);
    x_coord_upper(:,i) = data(:,1);
    y_coord_upper(:,i) = data(:,2);
    x_coord_lower(:,i) = data(:,1);
    y_coord_lower(:,i) = data(:,2);

    %Blade 1 and 2 (1 is upper, 2 is lower)
    
    %Adjusting for pitch, azimuth and make the blades turn to have better
    %view. Varying chord-mount location
    % Upper blade: rotation angle = pitch + azimuth [deg].
    rotate = blade_pitch + azimuth; 
    x_adjusted_upper(:,i) = chord_upper(i)*((x_coord_upper(:,i)-chord_mount(i))*cosd(rotate) - (y_coord_upper(:,i))*sind(rotate)); 
    y_adjusted_upper(:,i) = chord_upper(i)*((x_coord_upper(:,i)-chord_mount(i))*sind(rotate) + (y_coord_upper(:,i))*cosd(rotate));

    % Lower blade: rotation angle = azimuth only (lower blades are not pitched).
    rotate = azimuth;
    x_adjusted_lower(:,i) = chord_lower(i)*((x_coord_lower(:,i)-chord_mount(i))*cosd(rotate) - (y_coord_lower(:,i))*sind(rotate)); 
    y_adjusted_lower(:,i) = chord_lower(i)*((x_coord_lower(:,i)-chord_mount(i))*sind(rotate) + (y_coord_lower(:,i))*cosd(rotate));
end

% Translate each section to its radius on the circle: position (r*sin(-azimuth), r*cos(-azimuth)),
% i.e. on +y at azimuth 0 and moving counter-clockwise. (The 'cone angle' enters only through the heights below.)
%Account for cone angle
x_adjusted_upper = x_adjusted_upper + el_radius*sind(-azimuth);
y_adjusted_upper = y_adjusted_upper + el_radius*cosd(-azimuth);

x_adjusted_lower = x_adjusted_lower + el_radius*sind(-azimuth);
y_adjusted_lower = y_adjusted_lower + el_radius*cosd(-azimuth);

% Heights: root at the cross-beam (+-clearance/2 around tower_height), tip at span*cos(cone) above (upper)
% or below (lower) it.
%Including the span of the blade while accounting for cone angle
%Upper blade
z_bottom = zeros(length(x_adjusted_upper(:,1)),1); 
z_top =  z_bottom + span_upper*cosd(cone_upper);
z_blade_upper = [z_bottom z_top]  + clearance/2 + tower_height;

%lower blade
z_bottom = zeros(length(x_adjusted_upper(:,1)),1); 
z_top = z_bottom - span_lower*cosd(cone_lower);
z_blade_lower = [z_bottom z_top]  - clearance/2 + tower_height;

%Store this to geometry data structure
geom.blade1.x = x_adjusted_upper;
geom.blade1.y = y_adjusted_upper;
geom.blade1.z = z_blade_upper;

geom.blade2.x = x_adjusted_lower;
geom.blade2.y = y_adjusted_lower;
geom.blade2.z = z_blade_lower;


% Opposite blades: point reflection through the rotation axis (x -> -x, y -> -y).
%Blade 3 and 4 (3 is upper and 4 is lower)
geom.blade3.x = -geom.blade1.x;
geom.blade3.y = -geom.blade1.y;
geom.blade3.z = geom.blade1.z;

geom.blade4.x = -geom.blade2.x;
geom.blade4.y = -geom.blade2.y;
geom.blade4.z = geom.blade2.z;

%% Generating struts

% Cross-beam (labelled strut): airfoil section of chord chord_lower(1)/2 in the x-z plane, extruded along y
% from the axis to strut_length/2, then rotated with the rotor azimuth; strut2 is its mirror image.
%Struts to be displaced in height by quarter span from the center

%Reading the airfoil coordinates
data = readmatrix(airfoil);
x_coord = data(:,1);
y_coord = data(:,2);

x_adjusted = (x_coord-chord_mount(2)).*chord_lower(1)/2; 
z_adjusted = y_coord.*chord_lower(1)/2;

x_strut = [x_adjusted x_adjusted];
z_strut = [z_adjusted z_adjusted];

y_s_bottom = zeros(length(x_adjusted),1); 
y_s_top = y_s_bottom + strut_length/2;
y_strut = [y_s_bottom y_s_top];


% %Rotating the strut from blade perspective to the strut perspective
%Strut 1
rotate = -azimuth;
geom.strut1.x = x_strut*cosd(rotate) + y_strut*sind(rotate);
geom.strut1.y = y_strut*cosd(rotate) - x_strut*sind(rotate);
geom.strut1.z = z_strut + tower_height; %Adjusting the height such that it is at the tip of the tower

%Strut 2                                %Opposite of Strut 1
geom.strut2.x = -geom.strut1.x;
geom.strut2.y = -geom.strut1.y;
geom.strut2.z = geom.strut1.z;

%All these parameters are saved to the data structure 'geom' which is the
%output for this function
