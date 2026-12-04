% circle.m - draws a horizontal circle (constant height) in the current 3D axes, in black.
% h = circle(x, y, r, offset)
%   x, y   : centre of the circle in the horizontal plane (same units as the axes, e.g. X/D, Y/D)
%   r      : radius (same units; callers pass the local blade radius divided by D)
%   offset : height (z value) at which the circle is drawn (e.g. Z/D of a horizontal plane)
%   h      : line handle(s) returned by plot3
% Used in plot_validation_paper_contours.m to mark the local rotor diameter at each height of the
% time-averaged vertical-velocity planes (WES 2025, Fig. 13, solid black line). Holds the axes during the call.
function h = circle(x,y,r,offset)
hold on
th = 0:pi/50:2*pi;  % 101 azimuth samples from 0 to 2*pi [rad]
xunit = r * cos(th) + x;
yunit = r * sin(th) + y;
h = plot3(xunit, yunit, ones(length(xunit)).*offset, 'k');  % NOTE: ones(length(xunit)) builds a 101x101 matrix, so plot3 draws 101 identical circles (visually one); a vector would suffice
hold off