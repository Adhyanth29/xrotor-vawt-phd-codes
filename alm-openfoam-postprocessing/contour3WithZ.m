% contour3WithZ.m - draw iso-lines of a 2D field U, lifted onto a curved/tilted surface given by Z, with plot3.
% contour3WithZ(X, Y, Z, U, levels, varargin)
%   X, Y   : [ny x nx] meshgrid-style coordinate matrices of the plane (any length unit, e.g. normalised by D)
%   Z      : [ny x nx] third coordinate of each grid point (height at which each point is drawn)
%   U      : [ny x nx] field to contour (e.g. u/U_inf)
%   levels : contour levels passed to contourc (scalar number of levels or vector of level values)
%   varargin : line properties forwarded to plot3 (e.g. 'Color','k','LineWidth',1.5)
% No output; draws on the current axes (hold on). NOTE: no caller found in this folder (exploratory helper).
% Not linked to a publication (exploratory plotting helper).
function contour3WithZ(X, Y, Z, U, levels, varargin)
    % contour3WithZ - Plots contours of U at heights defined by Z using plot3
    %
    % Usage:
    % contour3WithZ(X, Y, Z, U, levels)
    % contour3WithZ(X, Y, Z, U, levels, 'LineColor', 'k', 'LineWidth', 1.5)

    % Generate contour matrix from U
    C = contourc(X(1,:), Y(:,1), U, levels);

    hold on;
    % Parse the contour matrix C: each block starts with a header column [level; n] followed by n (x,y) points.
    while ~isempty(C)
        level = C(1,1);  % contour level value of this segment (unused, kept for clarity)
        n = C(2,1);  % number of vertices in this segment
        segment = C(:,2:1+n);
        C(:,1:1+n) = [];

        x = segment(1,:);
        y = segment(2,:);
        % Interpolate Z at contour locations
        z = interp2(X, Y, Z, x, y, 'linear');

        % Plot the lifted contour
        plot3(x, y, z, varargin{:});
    end
end