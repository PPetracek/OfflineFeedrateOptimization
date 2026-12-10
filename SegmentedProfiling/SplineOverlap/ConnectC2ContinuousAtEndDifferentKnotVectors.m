function [KnotsEnd] = ConnectC2ContinuousAtEndDifferentKnotVectors(K1,K2,C2)
%ConnectC2ContinuousAtEnd - Given a spline (K1) and a second spline (K2,C2)
% such that the first spline ends on a point inside the second spline knot vector, 
% compute the lastthree control points of the first spline so that it connects 
% to the second spline with position, first and second derivative 
% matching at the endpoint.
%% INPUTS:

    degree = 3;
    ConnPnt = K1(end);

    if(ConnPnt<K2(1) || ConnPnt>K2(end))
        error("The end point of connected spline is outside the domain of the connected-to spline")
    end

    % Evaluate position, first and second derivative of spline 1 at the connection point
    NURBS2 = ConstructONurbsRow(C2,K2);
    [~,ck] =  NURBS2.DeriveCurve(1,ConnPnt,2); 

    pos  = ck(:,1,1);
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