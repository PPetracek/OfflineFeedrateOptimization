function [KnotStart] = ConnectC1ContinuousAtStart(K1,K2,C2)
%ConnectC2ContinuousAtEnd - Given a spline (K1) and a second spline (K2,C2)
% such that the first spline starts at an internal knot of the second
% spline, compute the first three control points of the first spline 
% so that it connects with
% position, first derivative matching at the endpoint.

    degree = 3;

    ConnPnt = K1(1);
    idx = find(K2 == ConnPnt, 1, "first");

    if isempty(idx)
        error("The start knot of the connecting spline is not present in the knot vector of the connected-to spline!");
    end

    % Evaluate position, first and second derivative of spline 2 at the connection point
    NURBS2 = ConstructONurbsRow(C2,K2);
    [~,ck] =  NURBS2.DeriveCurve(1,K2(idx),1); 

    pos = ck(:,1,1);
    der1 = ck(:,2,1);

    % Get relevant knot distances
    u_n   = K1(1 + (degree + 1));    
    u_np1 = K1(1);                   
    dt1 = u_n - u_np1;  

    % Recover Pn and Pn-1 from position and first derivative
    Pn  = pos;
    Pn1 = Pn + dt1 / degree * der1;

    KnotStart = [Pn, Pn1];
end