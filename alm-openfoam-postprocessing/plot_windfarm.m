% plot_windfarm.m - 3D sketch of a 3 x 3 VAWT farm layout: three rows of three H-type rotors, 5D streamwise
% and 3D lateral spacing (the spacings of the JRSE 2026 wind-farm study, D = 160 m, where the lateral rows are
% represented by cyclic boundaries; the match is in D and the spacings only). Illustration only, not linked to a
% published figure; output is figure 1, nothing is saved.
% Depends on: plot_3D_VAWT.m (rotor geometry; also needs NACA0018.xlsx).
% NOTE: plot_3D_VAWT returns geometry in its own model units (rotor diameter 300, blade length 300), but it is
% divided by D = 160 here, so each sketched rotor is ~1.9 layout units wide while the spacings are in units of D;
% the rotors are therefore not drawn to scale relative to the spacing. plot_3D_VAWT also draws one unscaled
% rotor into figure 1 before the loop.
%% Plot the windfarm
% Plot cylinders in a loop at different coordinates
D = 160;  % rotor diameter [m] used for normalisation
Uinf = 10;  % freestream velocity [m/s] (not used below)
spacing_x  = 5;  % streamwise spacing [D]
spacing_y = 3;  % lateral spacing [D]
% Rotor centre coordinates in units of D: X (streamwise) and Y (lateral) for the 9 turbines,
% column-wise (3 lateral positions at X = 0, then at 5D, then at 10D).
center_coords_xD = [0 0 0 spacing_x spacing_x spacing_x 2*spacing_x 2*spacing_x 2*spacing_x];
center_coords_yD = [-spacing_y 0 spacing_y -spacing_y 0 spacing_y -spacing_y 0 spacing_y];
rotor = plot_3D_VAWT(700,0);  % tower height 700 (model units), rotor azimuth 0 deg
% Draw tower, struts and blades of each rotor, shifted to its layout position.
for i= 1:length(center_coords_xD)
    f=figure(1);
    surf(rotor.tower.x/D+center_coords_xD(i),rotor.tower.y/D+center_coords_yD(i),rotor.tower.z/D,'FaceColor','k')
    hold on               
    surf(rotor.strut_top.x/D+center_coords_xD(i),rotor.strut_top.y/D+center_coords_yD(i),rotor.strut_top.z/D,'FaceColor','k')
    surf(rotor.strut_bot.x/D+center_coords_xD(i),rotor.strut_bot.y/D+center_coords_yD(i),rotor.strut_bot.z/D,'FaceColor','k')
    surf(rotor.blade1.x/D+center_coords_xD(i),rotor.blade1.y/D+center_coords_yD(i),rotor.blade1.z/D,'FaceColor','k')
    surf(rotor.blade2.x/D+center_coords_xD(i),rotor.blade2.y/D+center_coords_yD(i),rotor.blade2.z/D,'FaceColor','k')
    daspect([1 1 1])
    % % Plot volume cylinder
    % r = 150/300;
    % [X,Y,Z] = cylinder(r,200);
    % h = 300/300;
    % Z = Z*h;
    % %f = figure(1);
    % surf(X+center_coords_xD(i),Y+center_coords_yD(i),Z-150/300,'FaceAlpha',0.6,'EdgeColor','none')
    % %patch(X+center_coords_xD(i),Y+center_coords_yD(i),Z-150/300,'EdgeColor','k','FaceColor',[.7 .7 .7])
    % hold on
    % daspect([1 1 1])
    % colormap([0.7 0.7 0.7]);
    % % Plot circles for the edges fo the cylinder
    % teta=-pi:0.01:pi;
    % x=r*cos(teta)+center_coords_xD(i);
    % y=r*sin(teta)+center_coords_yD(i);
    % plot3(x,y,zeros(1,numel(x))+0.5,'-k')
    % plot3(x,y,zeros(1,numel(x))-0.5,'-k')
end    
daspect([1 1 1]);
box on