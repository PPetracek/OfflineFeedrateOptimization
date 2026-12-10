function ctrlPts = computeStartControlPoints(knotVec, v0, a0, degree)
% Computes the first three control points of a B-spline representing (ds/dt)^2
% to match initial feedrate (v0) and acceleration (a0)
% knotVec: Knot vector (assumed clamped)
% v0: Initial feedrate
% a0: Initial acceleration
% degree: Degree of the spline (only degree 3 is supported)

    if nargin < 4
        degree = 3;
    end
    assert(degree == 3, 'Only cubic B-splines are supported.');

    p = degree;
    u = knotVec;

    % Compute control points
    P0 = v0^2;
    dF = 2 * v0 * a0;

    denom1 = u(p+2) - u(p+1);  % u_{p+1} - u_p
    P1 = P0 + (denom1 / p) * dF;

    % Optional: second derivative term (set to 0 if not prescribing jerk)
    d2F = 0;
    denom2 = (u(p+2) - u(p+1)) * (u(p+1) - u(p));  % (u_{p+1} - u_p)(u_p - u_{p-1})
    P2 = 2*P1 - P0 + (denom2 / (p * (p - 1))) * d2F;

    ctrlPts = [P0; P1];
end


