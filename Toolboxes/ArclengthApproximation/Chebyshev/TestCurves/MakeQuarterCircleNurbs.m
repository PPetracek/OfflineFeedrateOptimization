function [ctrlPtsHom, knotVec, degree] = MakeQuarterCircleNURBS(R)
% Constructs a degree-2 NURBS curve that exactly traces a quarter circle
% from (R,0) to (0,R), using homogeneous coordinates.
%
% Outputs:
%   ctrlPtsHom : 4x3 matrix [X, Y, Z, W] for each control point
%   knotVec    : Knot vector for the NURBS
%   degree     : Degree of the curve (2)

    % Degree of the NURBS curve
    degree = 2;

    % Middle control point weight
    w = 1 / sqrt(2);

    % Control points in Euclidean space
    % P0 = (R, 0)
    % P1 = (R, R)
    % P2 = (0, R)
    ctrlPts = [ ...
        R,   0, 0;     % P0
        R,   R, 0;     % P1
        0,   R, 0      % P2
    ];

    % Corresponding weights
    weights = [1, w, 1];

    % Multiply (X,Y,Z) by W to get homogeneous coordinates
    ctrlPtsHom = zeros(3, 4);
    for i = 1:3
        ctrlPtsHom(i, :) = [ctrlPts(i, :) .* weights(i), weights(i)];
    end
    
    ctrlPtsHom = transpose(ctrlPtsHom);

    % Knot vector for clamped quadratic NURBS with 3 control points
    knotVec = [0 0 0 1 1 1];
end

