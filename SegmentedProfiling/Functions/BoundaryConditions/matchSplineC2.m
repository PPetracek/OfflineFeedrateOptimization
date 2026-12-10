function ctrlPts2 = matchSplineC2(knotVec1, knotVec2, lastCPs1)
% Constructs the first 3 control points of the second spline for C² continuity.
%
% Inputs:
% - knotVec1: Knot vector of the first spline
% - knotVec2: Knot vector of the second spline
% - lastCPs1: Last 3 control points of the first spline: [P_{n-2}; P_{n-1}; P_n]

    p = 3;  % Cubic spline

    Pm2 = lastCPs1(1, :);
    Pm1 = lastCPs1(2, :);
    Pm  = lastCPs1(3, :);

    % Knots from end of first spline
    u_m   = knotVec1(end - p);
    u_m1  = knotVec1(end - p - 1);
    u_m2  = knotVec1(end - p - 2);

    % First derivative of Spline 1 at endpoint
    d1 = (p / (u_m - u_m1)) * (Pm - Pm1);

    % Second derivative of Spline 1 at endpoint
    d2 = (p*(p-1)) / ((u_m - u_m1)*(u_m1 - u_m2)) * (Pm - 2*Pm1 + Pm2);

    % Knots from start of second spline
    v0 = knotVec2(p + 1); % v_0
    v1 = knotVec2(p + 2); % v_1
    v2 = knotVec2(p + 3); % v_2

    % Q0 = position match
    Q0 = Pm;

    % First derivative match
    Q1 = Q0 + (v1 - v0)/p * d1;

    % Second derivative match
    Q2 = (v2 - v1)^2 / (p*(p-1)) * d2 + 2*Q1 - Q0;

    ctrlPts2 = [Q0; Q1; Q2];
end

