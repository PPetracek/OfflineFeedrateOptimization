function [KnotStart] = ConnectC2ContinuousAtStartDifferentKnotVectors(K1,K2,C2)
%ConnectC2ContinuousAtStartDifferentKnotVectors - Given a spline (K1) 
% and a second spline (K2,C2) such that the first spline starts at an 
% internal knot of the second spline, compute the first three control 
% points of the first spline so that it connects with position, first 
% and second derivative matching at the endpoint.
%% INPUT:
% K1            - knot vector of spline 1  
% K2            - knot vector of spline 2
% C2            - control points of spline 2
% -------------------------------------------------------------------------
%% OUTPUT:
% KnotStart     - three initial control points of spline two ensuring C2
%                 continuity
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    degree = 3;

    ConnPnt = K1(1);
    idx = find(K2 == ConnPnt, 1, "first");

    if(isempty(idx))

        %"The connection point is not an internal knot. Insert the first
        % knot of K1 into K2 
        nn = nrbmak(C2,K2);
        nn_u = nrbkntins(nn,(ConnPnt-K2(1))/(K2(end)-K2(1)));

        C2 = transpose(nn_u.coefs(1,:));
        K2 = K2(1) + nn_u.knots.*(K2(end)-K2(1));
    end

    if(ConnPnt<K2(1) || ConnPnt>K2(end))
        error( ...
            "The start point of connected spline is " + ...
            "outside the domain of the connected-to spline")
    end

    % Evaluate position, first and second derivative of 
    % spline 2 at the connection point
    NURBS2 = ConstructONurbsRow(C2,K2);
    [~,ck] =  NURBS2.DeriveCurve(1,ConnPnt,2); 

    pos = ck(:,1,1);
    der1 = ck(:,2,1);
    der2 = ck(:,3,1);

    % Get relevant knot distances
    u_n   = K1(1 + (degree + 1));    % u_{n - 3}
    u_nm1 = K1(1 + (degree + 2));    % u_{n - 4}
    u_np1 = K1(1);                   % u_{n+1}
    dt1 = u_n - u_np1;  
    dt2 = u_nm1- u_np1;

    % Recover Pn and Pn-1 from position and first derivative
    Pn  = pos;
    Pn1 = Pn + dt1 / degree * der1;

    % Recover Pn-2 from second derivative
    Pn2 = (dt1) * (dt2) / (degree*(degree-1))*der2 - ...
        dt2/dt1*Pn + (dt1+dt2)/dt1*Pn1;

    KnotStart = [Pn, Pn1, Pn2];
end

