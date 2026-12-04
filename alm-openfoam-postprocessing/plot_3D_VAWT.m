% plot_3D_VAWT.m - function that builds (and draws in figure 1) a simple 3D sketch of a two-bladed H-type VAWT:
% a cylindrical tower, two box-shaped struts (cross-arms) and two straight blades with an airfoil cross-section.
% Used only for illustration, e.g. by plot_windfarm.m to draw a wind-farm layout. Not a load or flow model. Not linked
% to a publication.
%
% VAWT_geom = plot_3D_VAWT(tower_height, des_phase)
%   tower_height : tower length h in model units (the original comment says mm; plot_windfarm.m passes 700)
%   des_phase    : rotor azimuth [deg]; struts and blades are rotated about the vertical axis by this angle
%                  (rotation by -des_phase, i.e. clockwise seen from above, with the formulas below)
%   VAWT_geom    : struct with fields tower, strut_top, strut_bot, blade1, blade2, each with x, y, z arrays
%                  suitable for surf/patch (same model units).
% Hard-coded sketch geometry (model units): blade radius 150 (rotor diameter 300), blade length 300, chord 30,
% strut width 30 and thickness 4, tower radius 10. The rotor is centred roughly at z = 0 (blades span about
% z = h-848 .. h-548, i.e. -148 .. 152 for h = 700); the offsets 77, 850 and 75 are visual placement values.
% Requires NACA0018.xlsx (airfoil x/c, y/c coordinates, columns 1-2) on the path.
% NOTE: the function also opens and draws into figure(1) as a side effect.
function VAWT_geom = plot_3D_VAWT(tower_height,des_phase)


%% Plotting a cylinder for the tower (dimnesions need to be in mm) 
% Tower: cylinder of radius r and length h, shifted so that its top is at z = 77.
r = 10;  % tower radius (model units)
[X,Y,Z] = cylinder(r);
h = tower_height;%457.80;
Z = Z*h;
% Append to a structure
VAWT_geom.tower.x = X; 
VAWT_geom.tower.y = Y;
VAWT_geom.tower.z = Z-h+77; 
figure(1)
surf(VAWT_geom.tower.x,VAWT_geom.tower.y,VAWT_geom.tower.z,'EdgeColor','k')
daspect([1 1 1])
hold on

%% Plot the struts 
% Struts: a box of 300 x 30 x 4 (x from -150 to 150) defined by its 8 corner points; idx lists the
% vertices of the 6 faces (one face per column after the transpose) for patch().
coord = [...
    -150    -30/2    0;
    150    -30/2    0;
    150    30/2    0;
    -150    30/2    0;
    -150    -30/2    -4;
     150    -30/2    -4;
     150    30/2    -4;
    -150    30/2    -4;];
idx = [4 8 5 1 4; 1 5 6 2 1; 2 6 7 3 2; 3 7 8 4 3; 5 8 7 6 5; 1 4 3 2 1]';  % 6 faces x 5 vertices (closed loops), transposed to 5 x 6
%x = [-250 ; -250 ; -250 ; -250 ; 250 ; 250 ; 250; 250]; 
%y = [-74.25/2 ; 74.25/2 ; -74.25/2 ; 74.25/2 ; -74.25/2 ; 74.25/2 ; -74.25/2 ;  74.25/2]; 
%z = [ h ; h ; h+10 ; h+10 ; h ; h ; h+10 ; h+10];
xc = coord(:,1);
yc = coord(:,2);
zc = coord(:,3);
%ax(1) = subplot(2,1,1);
%view(3);
% Append to a structure
VAWT_geom.strut_top.x = xc(idx); 
VAWT_geom.strut_top.y = yc(idx);
VAWT_geom.strut_top.z = zc(idx)+77;   % top strut at z = 77 (same height as the top of the tower)
figure(1)
patch(VAWT_geom.strut_top.x, VAWT_geom.strut_top.y, VAWT_geom.strut_top.z, 'r', 'facealpha', 0.1);

% Append to a structure
VAWT_geom.strut_bot.x = xc(idx); 
VAWT_geom.strut_bot.y = yc(idx);
VAWT_geom.strut_bot.z = zc(idx)-150+77;   % bottom strut 150 units below the top strut
patch(VAWT_geom.strut_bot.x, VAWT_geom.strut_bot.y, VAWT_geom.strut_bot.z, 'r', 'facealpha', 0.1);



%% Plotting the blades 
% Blades: airfoil section (x/c, y/c) rotated by aoa_d = +/-90 deg about mid-chord so that the chord is
% tangential (along y) at x = +/-150, scaled by the chord and extruded over a length of 300 in z.
num = xlsread('NACA0018.xlsx'); % does not matter that this is not NACA0012
x = num(:,1); 
y = num(:,2); 
aoa_d = 90;   % rotation of the section [deg]
x_t = (x-0.5)*cosd(aoa_d) - (y)*sind(aoa_d);%+0.5; 
y_t = (x-0.5)*sind(aoa_d) + (y)*cosd(aoa_d);
chord_l = 30; % Chord in mm
xc = x_t*chord_l; 
yc = y_t*chord_l;
z_bottom = zeros(length(xc),1); 
z_top =  zeros(length(xc),1)+300;  % blade length 300 (model units)
zc_d = [z_bottom z_top]; 
xc_d = [xc xc]; 
yc_d = [yc yc];
% Blade 1 placed at x = +150 (radius 150).
xc_a = xc_d + 150; % Last value is correction based on visual
yc_a = yc_d; % Last value is correction based on visual
zc_a = zc_d+h; % Last value is correction based on visual

VAWT_geom.blade1.x = xc_a; 
VAWT_geom.blade1.y = yc_a;
VAWT_geom.blade1.z = zc_a-850-75+77; 

figure(1)
surf(VAWT_geom.blade1.x,VAWT_geom.blade1.y,VAWT_geom.blade1.z)

aoa_d = -90; 
x_t = (x-0.5)*cosd(aoa_d) - (y)*sind(aoa_d);%+0.5; 
y_t = (x-0.5)*sind(aoa_d) + (y)*cosd(aoa_d);
chord_l = 30; % Chord in mm
xc = x_t*chord_l; 
yc = y_t*chord_l;
z_bottom = zeros(length(xc),1); 
z_top =  zeros(length(xc),1)+300;
zc_d = [z_bottom z_top]; 
xc_d = [xc xc]; 
yc_d = [yc yc];
% Blade 2 placed at x = -150 (opposite side).
xc_a = xc_d - 150; % Last value is correction based on visual
yc_a = yc_d; % Last value is correction based on visual
zc_a = zc_d +h; % Last value is correction based on visual

VAWT_geom.blade2.x = xc_a; 
VAWT_geom.blade2.y = yc_a;
VAWT_geom.blade2.z = zc_a-850-75+77; 
surf(VAWT_geom.blade2.x,VAWT_geom.blade2.y,VAWT_geom.blade2.z)

% Rotate struts and blades about the vertical axis through (center_cord_x, center_cord_y) by the phase:
% x' = x cos(phase) + y sin(phase), y' = -x sin(phase) + y cos(phase). The tower is axisymmetric and not rotated.
% Adjust everything for the phase 
% Only need to adjust the cross-beam and the blades
phase = des_phase;   % rotor azimuth [deg]
% center is 0,0
center_cord_x = 0; 
center_cord_y = 0; 

% Project the crossbeam
Xr_top =  (VAWT_geom.strut_top.x-center_cord_x)*cosd(phase) + (VAWT_geom.strut_top.y-center_cord_y)*sind(phase) + center_cord_x;
Yr_top = -(VAWT_geom.strut_top.x-center_cord_x)*sind(phase) + (VAWT_geom.strut_top.y-center_cord_y)*cosd(phase) + center_cord_y;

Xr_bot =  (VAWT_geom.strut_bot.x-center_cord_x)*cosd(phase) + (VAWT_geom.strut_bot.y-center_cord_y)*sind(phase) + center_cord_x;
Yr_bot = -(VAWT_geom.strut_bot.x-center_cord_x)*sind(phase) + (VAWT_geom.strut_bot.y-center_cord_y)*cosd(phase) + center_cord_y;

% Project the blades 
Xr1 =  (VAWT_geom.blade1.x-center_cord_x)*cosd(phase) + (VAWT_geom.blade1.y-center_cord_y)*sind(phase) + center_cord_x;
Yr1 = -(VAWT_geom.blade1.x-center_cord_x)*sind(phase) + (VAWT_geom.blade1.y-center_cord_y)*cosd(phase) + center_cord_y;

Xr2 =  (VAWT_geom.blade2.x-center_cord_x)*cosd(phase) + (VAWT_geom.blade2.y-center_cord_y)*sind(phase) + center_cord_x;
Yr2 = -(VAWT_geom.blade2.x-center_cord_x)*sind(phase) + (VAWT_geom.blade2.y-center_cord_y)*cosd(phase) + center_cord_y;

VAWT_geom.strut_top.x = Xr_top; 
VAWT_geom.strut_top.y = Yr_top;

VAWT_geom.strut_bot.x = Xr_bot; 
VAWT_geom.strut_bot.y = Yr_bot;


VAWT_geom.blade1.x = Xr1; 
VAWT_geom.blade1.y = Yr1;
VAWT_geom.blade2.x = Xr2; 
VAWT_geom.blade2.y = Yr2;

end