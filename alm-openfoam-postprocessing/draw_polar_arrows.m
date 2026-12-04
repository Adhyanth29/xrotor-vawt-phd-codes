% draw_polar_arrows.m - overlay radial arrows on a polar plot (polarplot) to visualise the sign and size of a
% blade load at selected azimuths (e.g. normal-load polar plots).
% draw_polar_arrows(normal_force, azimuth, n_arrows, spacing)
%   normal_force : vector of radial values (e.g. normalised normal load) used as arrow length, same length as azimuth
%   azimuth      : vector of azimuth angles [deg]
%   n_arrows     : number of lines used to draw each arrow head (even number; half drawn on each side)
%   spacing      : plot an arrow every 'spacing'-th azimuth index
% No output; draws onto the current polar axes. Positive values give outward-pointing heads, negative inward.
% Not linked to a publication (exploratory helper; no caller found in this folder).
%%Function to draw the arrows on for the poalr plot

function draw_polar_arrows(normal_force, azimuth, n_arrows, spacing)
for i = 1:spacing:length(azimuth)
    % Polar plot with arrows
    %%%Data %%%%
    resultant_direction = azimuth(i)*pi/180;  % arrow direction [rad]
    resultant_length = normal_force(i);  % arrow length = load value (radial coordinate)
    %%arrow head %%%%
    if resultant_length>0
        arrowhead_length    = 0.1;%resultant_length/5; % arrow head length relative to resultant_length
    else
        arrowhead_length    = -0.1;
    end
    num_arrowlines = n_arrows;
    arrowhead_angle = deg2rad(30); % degrees
    %%arrow tip coordinates %%%%
    t1 = repmat(resultant_direction,1,num_arrowlines);  % polar angle of the arrow tip, repeated for each head line
    r1 = repmat(resultant_length,1,num_arrowlines);  % radius of the arrow tip, repeated for each head line
    %%arrow base coordinates %%%%
    % Half-widths of the arrow-head lines, fanned over 0..arrowhead_angle.
    b = arrowhead_length.*tan(linspace(0,arrowhead_angle,num_arrowlines/2));
    %theta = atan(b./(resultant_length-arrowhead_length));
    theta = atan(b./(1-arrowhead_length));  % angular offsets of the head lines (uses a reference length of 1 instead of the arrow length)
    pre_t2 = [theta, -theta];
    r2 = (resultant_length-arrowhead_length)./cos(pre_t2);  % radius of the arrow-head base points
    t2 = t1(1)+pre_t2;  % polar angles of the arrow-head base points
    %%plot %%%%
    % subplot(1,3,1)
    polarplot([t1(1) t1(1)],[0 r1(1)-0.9*arrowhead_length],'k','linewidth',2)  % arrow shaft from the origin to just below the tip
    hold on
    polarplot([t1; t2],[r1; r2],'k')
end