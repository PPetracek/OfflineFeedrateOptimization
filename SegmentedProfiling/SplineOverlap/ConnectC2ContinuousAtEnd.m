function [KnotsEnd] = ConnectC2ContinuousAtEnd(K1,K2,C2)
%ConnectC2ContinuousAtEnd - Given a cubic spline (K1) and 
% a second cubic spline (K2,C2) such that the first spline ends 
% on and internal knot of the first spline, compute the last
% three control points of the first spline so that it connects with
% position, first and second derivative matching at the endpoint 
% (C2 continuity).
%% INPUT:
% K1        - knot vector of the first spline
% K2        - knot vector of the second spline
% C2        - control point of the second spline
% -------------------------------------------------------------------------
%% OUTPUT:
% KnotsEnd  - the last three control points that guarantee C2 continuity at
%             the endpoint of curve 1  
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    
    degree = 3;

    ConnPnt = K1(end);
    idx = find(K2 == ConnPnt, 1, "first");

    if isempty(idx)
        error("The end knot of the connecting spline is not present " + ...
            "in the knot vector of the connected-to spline!");
    end

    % Evaluate position, first and second derivative 
    % of spline 1 at the connection point
    NURBS2 = ConstructONurbsRow(C2,K2);
    [~,ck] =  NURBS2.DeriveCurve(1,K2(idx),2); 

    pos = ck(:,1,1);
    der1 = ck(:,2,1);
    der2 = ck(:,3,1);

    % Get relevant knot distances
    u_n   = K1(end - (degree + 1));    % u_{n - 3}
    u_nm1 = K1(end - (degree + 2));    % u_{n - 4}
    u_np1 = K1(end);                   % u_{n+1}
    dt1 = u_np1 - u_n;  
    dt2 = u_np1 - u_nm1;

    % Recover Pn and Pn-1 from position and first derivative
    Pn  = pos;
    Pn1 = Pn - dt1 / degree * der1;

    % Recover Pn-2 from second derivative
    Pn2 =     (dt1) * (dt2) / (degree*(degree-1))*der2 -dt2/dt1*Pn + (dt1+dt2)/dt1*Pn1;

    KnotsEnd = [Pn2, Pn1, Pn];
end

