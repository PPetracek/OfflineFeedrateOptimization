function [curve_vals] = SpapsEvalAtChebyshevPoints(curve,n_cheb)
%SPAPSEVALATCHEBYSHEVPOINTS Evaluate a spline function at a defined number
%of chebyshev points in each knot span
%% INPUT:
% curve             - a curve object produced by spaps
% n_cheb            - number of Chebyshev points in each knot span
%                     If a value is not provided, n_cheb is selected as the
%                     degree of curve   
% -------------------------------------------------------------------------
%% OUTPUT:
% curve_vals        - M*3 matrix, with the i-th row representing the 
%                     value at the i-th point  
%                     M equals the n_cheb*N, where N is the number of knot 
%                     spans with nonzero length   
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    
    if nargin == 1
        n_cheb = curve.order-1;
    end
    
    % Get evaluation points
    eval_pnts = GetKnotVectorChebyshevPointsPerSpan( ...
        curve.order-1, ...
        n_cheb, ...
        curve.knots);
    
    % Transform to an Nx3 matrix
    curve_vals = transpose(fnval(curve,eval_pnts));
    if(size(curve_vals, 2) == 2)
        % Append Z-coord to convert to same format as samples
        curve_vals = [curve_vals, zeros(size(curve_vals,1),1)];
    end
end

