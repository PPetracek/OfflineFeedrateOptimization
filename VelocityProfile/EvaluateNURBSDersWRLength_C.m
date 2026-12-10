function dersWRS = EvaluateNURBSDersWRLength_C(nurbsCurve, Upoints)
%EvaluateNURBSDersWRLength_C - Call C function ther returns derivatives of
%given NURBS curve
%% PURPOSE
% Calculate derivaties of NURBS curve in x, y and z at selected u parametr
% values using OpenNURBS via MEX
%% INPUT:  
% nurbsCurve         - Initialized OPENNURBSwrapper object representing the NURBS CURVE
% Upoints            - Row vector of parametre points at which we want to evaluate derivatives with respect to length
%% OUTPUT: 
% dersWRS(m,n,u)     - 3 dimensional matix of derivations of original curve where 
%                      m - dimension of the derivative correponding to the dimensions of NURBS curves control points dimensions
%                      n - 1 - function, 2 - first derivative, 3 - second derivative, 4 - third derivative 
%                      u - sequence of parameter u in <0,1> values at which the derivatives should be taken 

%% IMPLEMENTATION:

    if any(diff(sort(Upoints)) < 1e-10)
        warning("Very close or repeated u values in Upoints — may cause instability.");
    end

    [result,dersWRU] = nurbsCurve.DeriveCurve(numel(Upoints), Upoints, 3);
    Pu = zeros(1,numel(Upoints));
    for i =1:numel(Upoints)
        Pu(1,i) = (dersWRU(1,2,i)^(2)+dersWRU(2,2,i)^(2)+dersWRU(3,2,i)^(2));
    end

    minNorm = 1e-12;
    Pu(Pu < minNorm^2) = minNorm^2;

    dUdS = [1,numel(Upoints)];
    for i = 1:numel(Upoints)
       dUdS(1,i) = 1/sqrt(Pu(1,i)); 
    end
    d2UdS2 = [1,numel(Upoints)];
    for i = 1:numel(Upoints)
        d2UdS2(1,i) = -(dersWRU(1,2,i)*dersWRU(1,3,i)+dersWRU(2,2,i)*dersWRU(2,3,i)+dersWRU(3,2,i)*dersWRU(3,3,i))/(Pu(1,i))^(2);
    end
    d3UdS3 = [1,numel(Upoints)];
    for i = 1:numel(Upoints)
       A = ((dot(dersWRU(:,3,i),dersWRU(:,3,i))+dot(dersWRU(:,2,i),dersWRU(:,4,i)))*sqrt(Pu(1,i))-dot(dersWRU(:,2,i),dersWRU(:,3,i))*(dot(dersWRU(:,2,i),dersWRU(:,3,i))/sqrt(Pu(1,i))))/Pu(1,i); 
       % previous erroneous evaluation:
	   %d3UdS3(1,i) = -A*(dUdS(1,i))^(4)+3*((d2UdS2(1,i))^(2))*((dUdS(1,i))^(5));
	   d3UdS3(1,i) = -A * dUdS(1,i)^4 + 3 * d2UdS2(1,i)^2 / dUdS(1,i);
    end
    dersWRS = zeros(3,4,numel(Upoints));
    %0-th derivatives (evaluation)
    dersWRS(:,1,:) = dersWRU(:,1,:);
    %1-st derivatives
    for i =1:numel(Upoints)
       dersWRS(:,2,i) = dersWRU(:,2,i).*dUdS(1,i); 
    end
    %2-nd derivatives
    for i = 1: numel(Upoints)
       dersWRS(:,3,i) = dersWRU(:,3,i).*(dUdS(1,i)^(2)) + dersWRU(:,2,i).*d2UdS2(1,i);
    end
    %3-rd derivatives
    for i = 1: numel(Upoints)
       dersWRS(:,4,i) = dersWRU(:,4,i).*(dUdS(1,i)^(3)) + 3*(dersWRU(:,3,i).*(dUdS(1,i)*d2UdS2(1,i))) + dersWRU(:,2,i).*d3UdS3(1,i);
    end
end