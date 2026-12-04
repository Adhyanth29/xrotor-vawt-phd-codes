% interpolate_Cl_Cd.m - linear interpolation of an airfoil polar at a single angle of attack.
% interpolatedValue = interpolate_Cl_Cd(xOld, yOld, xNew)
%   xOld : vector of tabulated angles of attack of the polar [deg], monotonically increasing
%   yOld : vector of the tabulated coefficient (Cl or Cd) [-], same length as xOld
%   xNew : scalar angle of attack at which the coefficient is wanted [deg] (same unit as xOld)
%   interpolatedValue : scalar Cl or Cd at xNew [-]
% Uses the two tabulated points bracketing xNew (nearest point plus its neighbour) and a straight line
% between them: y = y_M + (y_P - y_M)/(x_P - x_M) * (xNew - x_M). Inside the table range this equals
% interp1(xOld,yOld,xNew,'linear') for sorted data.
% NOTE: there is NO extrapolation. For xNew below xOld(1) or above xOld(end) the index clipping gives
% indexM = indexP, the slope becomes 0/0 and the function returns NaN (as interp1 without 'extrap'). The polar
% must therefore cover every angle of attack that occurs (e.g. a full -180..180 deg polar).
% Called by calculate_hrotor_performance_parameters*.m and calculate_xrotor_performance_parameters.m to
% re-evaluate Cl/Cd from the ALM angle of attack.
% Not linked to a publication by itself (helper; see the calling functions' headers for their paper links).
function interpolatedValue = interpolate_Cl_Cd(xOld, yOld, xNew)
    % index: tabulated point closest to xNew.
    [~, index] = min(abs(xNew - xOld));

    % Choose bracketing indices: indexM = lower point, indexP = upper point (clipped to the table ends;
    % if xNew lies outside the table both indices coincide and the result below is 0/0 = NaN).
    if xNew < xOld(index)
        indexP = index;
        indexM = max(1, index - 1);
    elseif xNew > xOld(index)
        indexP = min(length(xOld), index + 1);
        indexM = index;
    else
        % If xNew matches xOld[index], return the corresponding y value directly
        interpolatedValue = yOld(index);
        return;
    end
    
    interpolatedValue = yOld(indexM) + ((yOld(indexP) - yOld(indexM)) / (xOld(indexP) - xOld(indexM))) * (xNew - xOld(indexM));
end