function [knots,ctrlPnts] = QuarterCircleSpline(R)
%QUARTERCIRCLESPLINE Summary of this function goes here
%   Detailed explanation goes here

alpha = 4 * (sqrt(2) - 1) / 3;  % ≈ 0.5522847498
% Control points for quarter circle from (R, 0) to (0, R)
ctrlPnts = [R,     0;
                 R,     alpha*R;
                 alpha*R, R;
                 0,     R];

ctrlPnts = transpose(ctrlPnts);

% Open uniform knot vector
knots = [0 0 0 0 1 1 1 1];
end

