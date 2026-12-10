function [Cnew,Knew] = StitchConnectedAtEndpoint(C1,K1,C2,K2, degree)
%STITCHCONNECTEDATENDPOINT Given two spline curves where the start 
% of second curve is connected with maximal degree of continuity 
% to the end of the first curve, compute knot vector and control points 
% of a curve representing the union of the two curves with the connection
% point knot with multiplicity one.
%% IMPLEMENTATION:

    if(nargin == 4)
        % Default: cubic spline
        degree = 3;
    end
    
    % Convert inputs to row vectors
    C1 = transpose(C1(:));
    C2 = transpose(C2(:));

    K1 = transpose(K1(:));
    K2 = transpose(K2(:));

    assert(K1(end)==K2(1), ...
        "End of first spline's knot vector does not coincide with " + ...
        "the start of the second spline's knot vector");

    % Create knot vector and control points of a connected spline
    K = [K1, K2(degree+2:end)];
    C = [C1, C2];

    Knormalized = (K-K(1))/(K(end)-K(1)); % Normalized knot vector (required )
    r = numel(K1);          % index of the last occurrence of the knot to be removed
    u = Knormalized(r);     % Knot to be removed
    s = degree+1;           % multiplicity of the knot to be removed
    num = degree;           % Number of knot removals requested
    d = 5*1e-3;             % curve deviation tolerance

    % Attempt to remove the multiple occurrence of the knot at the end of
    % first curve
    crv = nrbmak(C,Knormalized);
    [rcrv, remflag] = crvkntremove(crv,u,r,s,num,d);

    assert(remflag == num, ...
    "Failed to remove first spline knot vector the requested number of times. " + ...
    "First check if slightly increasing the curve deviation tolerance " + ...
    "d does not fix the problem");

    % Extract coefficients
    Cnew = rcrv.coefs(1,:);
    
    % Convert the knot vector back to original range
    Knew_norm = rcrv.knots(:);
    Knew = K(1) + Knew_norm*(K(end)-K(1));
end

