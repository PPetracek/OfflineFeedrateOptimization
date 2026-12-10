function [KnotsEnd] = ConnectC1ContinuousAtEnd(K1,K2,C2)
%ConnectC1Continuous - given a spline and a knot vector of a second spline
% which ends on an internal knot of this spline, 
% find the last two control points of the second spline such that the 
% second spline connects to the first spline with C1 continuity at its end
%% INPUT:
% K1            - clamped knot vector of spline that is to be connected
% K2            - a clamped knot vector of the spline that is connected to    
% C2            - a control point vector of the spline that is connected to
% -------------------------------------------------------------------------
%% OUTPUT:
% KnotsEnd      - a 3x2 matrix
%               - 1st column represents the second to last control point
%               - 2nd column represents the last control point 
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    degree = 3;

    ConnPnt = K1(end);
    idx = find(K2==ConnPnt,1,"first");

    if(isempty(idx))
        % The last knot of the second spline is not present in the knot
        % vector of the first spline.
        error("ConnectC1Continuous: The end knot of connecting spline is not present in the knot vector of the connected-to spline!");
    end

    nurbs2 = nrbmak(C2,K2);
    % Evaluate position and first derivative of spline 1 at t = V(end)
    [pos, der] = nrbdeval(nurbs2, nrbderiv(nurbs2), nurbs2.knots(idx));
    
    % Derivative formula: solve for P_{n-1}
    u_n = K1(end - (degree+1));     % K1(end - 3)
    u_np = K1(end);                 % K1(end)
    dt = u_np - u_n;
    
    %dt2 = K2(idx)-K2(idx-1);
    % Local rescaling, required to match size of the derivative
    % This is done because nrbmak automatically converts knot vectors
    % to a normalized representation
    scale = 1/(K2(end)-K2(1)); %dt2/(K2(end)-K2(1));  
    
    Pn = pos;
    Pn_1 = Pn - dt /degree *der*scale;

    KnotsEnd = [Pn_1,Pn];
end