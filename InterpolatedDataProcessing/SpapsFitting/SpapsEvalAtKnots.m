function [curve_vals] = SpapsEvalAtKnots(curve)
%SPAPSEVALATKNOTS Summary of this function goes here
%   Detailed explanation goes here


%% IMPLEMENTATION:

    % Evaluate at knot vector points
    eval_pnts = curve.knots(curve.order:end-curve.order+1);
    
    % Transform to an Nx3 matrix
    curve_vals = transpose(fnval(curve,eval_pnts));
    if(size(curve_vals, 2) == 2)
        % Append Z-coord to convert to same format as samples
        curve_vals = [curve_vals, zeros(size(curve_vals,1),1)];
    end
end

