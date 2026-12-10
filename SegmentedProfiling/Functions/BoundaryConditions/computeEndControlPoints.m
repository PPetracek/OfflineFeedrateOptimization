function ctrlPts = computeEndControlPoints(knotVec, v_end, a_end)
% Prescribe the last two control points of a degree-3 B-spline representing (ds/dt)^2
% over arclength s
%
% Inputs:
%   knotVec : knot vector in arclength domain (assumed clamped)
%   v_end   : desired feedrate at end (ds/dt at s = s_end)
%   a_end   : desired acceleration at end (d^2s/dt^2 at s = s_end)
%
% Outputs:
%   c_last        : last control point (value of (ds/dt)^2 at s = end)
%   c_second_last : second-to-last control point (for slope matching)

    p = 3;  % degree
    
    u_n = knotVec(end - p);        % last relevant knot
    u_np = knotVec(end - (p+1));   % knot at (n - p)

    df_end = 2 * a_end; % Follows from 0.5q' = a_tan

    c_last = v_end^2;
    c_second_last = c_last - (u_n - u_np)/p * df_end;

    ctrlPts = [c_second_last;c_last];
end

