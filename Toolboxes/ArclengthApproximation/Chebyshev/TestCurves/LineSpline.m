function [knots, ctrlPnts] = LineSpline(L)
%LINESPLINE Summary of this function goes here
%   Detailed explanation goes here
ctrlPnts = [0, 0;
         L/3, 0;
         2*L/3, 0;
         L, 0];  % Use three internal points to define a straight line

ctrlPnts = transpose(ctrlPnts);

% Open uniform knot vector for clamped spline
knots = [0 0 0 0 1 1 1 1];
end

