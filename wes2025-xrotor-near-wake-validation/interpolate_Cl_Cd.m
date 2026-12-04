% interpolate_Cl_Cd.m - linear interpolation of an airfoil polar at a single angle of attack.
% interpolatedValue = interpolate_Cl_Cd(xOld, yOld, xNew)
%   xOld : vector of tabulated angles of attack of the polar [deg], monotonically increasing
%   yOld : vector of the tabulated coefficient (Cl or Cd) [-], same length as xOld
%   xNew : scalar angle of attack at which the coefficient is wanted [deg] (same unit as xOld)
%   interpolatedValue : scalar Cl or Cd at xNew [-]
% Uses the two tabulated points bracketing xNew (nearest point plus its neighbour) and a straight line
% between them: y = y_M + (y_P - y_M)/(x_P - x_M) * (xNew - x_M).
% NOTE: if xNew lies below xOld(1) or above xOld(end), indexM == indexP and the formula gives 0/0 = NaN
% (no extrapolation). Inside the table it is equivalent to interp1(xOld, yOld, xNew, 'linear').
% Called by plot_validation_paper_contours.m (WES 2025) to re-evaluate Cl/Cd of the input polar at the
% angles of attack output by CACTUS. Identical copy in ALM-OpenFOAM/Adhyanth_cases/.
function interpolatedValue = interpolate_Cl_Cd(xOld, yOld, xNew)
    % index: tabulated point closest to xNew.
    [~, index] = min(abs(xNew - xOld));

    % Choose bracketing indices: indexM = lower point, indexP = upper point (clipped to the table ends).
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