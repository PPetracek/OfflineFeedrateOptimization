function [Coefficients, EstimatedUValues] = FitFCPolynomial_C(nurbs_curve, Uvalues, Lvalues)
%FitFCPolynomial_C - fit 7th degree polynomial to data points
%% PURPOSE:
% A 7th order polynomial is fitted to the data specified by Uvalues 
% and Lvalues so that the boundary conditions on du/ds and du2/ds2 
% are satisfied. The error of the fit is estimated by the least squares 
% method. The constrained optimization problem is solved 
% via Lagrange multipliers.
% -------------------------------------------------------------------------
%% INPUT:
% nurbs_curve - Initialized OPENNURBSwrapper object representing the 
%               NURBS curve whose arclength approximation is being
%               calculated
% Uvalues     - a 1*numPoints array
%             - division of the nurbs parameter interval on which
%               we aim to fit a correction polynomial
% Lvalues     - a 1*numPoints array
%             - approximate arclengths of nurbs_curve evaluated
%               at the points of Uvalues
% -------------------------------------------------------------------------
%% OUTPUT:
% Coefficients      - a 8*1 array of coefficients of the fitted 
%                     normalized polynomial ordered by descending degree  
% EstimatedValues   - a 8*1 array where the i-th value represents 
%                     the polynomial evaluation at Uvalues(i)  
% -------------------------------------------------------------------------
%% SOURCE:
% This method follows the one described in: 
% [Heng, M., Erkormaz, K.] Design of a NURBS interpolator with minimal
% feed fluctuation and continuous feed rate capability. INTERNATIONAL
% JOURNAL OF MACHINE TOOLS & MANUFACTURE 2010 Vol. 50 Issue 3, 
% Pages 281--293, DOI: 10.1016/j.ijmachtools.2009.11.005
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    number_of_points = numel(Lvalues);
    %Normalize Lvalues
    Lvalues_normalized = NormalizeLValues(Lvalues);

    %Define matrix Phi-----------------------------------------------------
    Phi = zeros(number_of_points, 8);
    %Fill first row
    Phi(1,:) = [0,0,0,0,0,0,0,1];
    %Fill second to second to last rows
    for i = 2:(number_of_points-1)
       for j = 1:8
       Phi(i,j) = (Lvalues_normalized(i))^(8-j); 
       end
    end
    %Fill last row
    Phi(number_of_points,:) = [1,1,1,1,1,1,1,1];
    %--------------------------------------------------------------------------
    %Define PhiTPhi = PhiT*Phi
    PhiTPhi = transpose(Phi)*Phi;
    %--------------------------------------------------------------------------
    [~,ders] = nurbs_curve.DeriveCurve(2 , [Uvalues(1),Uvalues(end)], 2);

    %Evaluate first derivatives of u with respect to s at initial and final
    %points
    u_s_init  = 1/sqrt(ders(1,2,1)^(2) +  ders(2,2,1)^(2) +  ders(3,2,1)^(2));
    u_s_final = 1/sqrt(ders(1,2,2)^(2) +  ders(2,2,2)^(2) +  ders(3,2,2)^(2));

    %Evaluate second derivatives of u with respect to s at initial and final
    %points
    u_ss_init =  (-1)*((( ders(1,2,1)^(2) +  ders(2,2,1)^(2) +  ders(3,2,1)^(2))^(-2)) * (( ders(1,2,1)* ders(1,3,1) +  ders(2,2,1)* ders(2,3,1) +  ders(3,2,1)* ders(3,3,1))));
    u_ss_final = (-1)*((( ders(1,2,2)^(2) +  ders(2,2,2)^(2) +  ders(3,2,2)^(2))^(-2)) * (( ders(1,2,2)* ders(1,3,2) +  ders(2,2,2)* ders(2,3,2) +  ders(3,2,2)* ders(3,3,2))));

    deltaS = Lvalues(end) - Lvalues(1);

    Ksi = [Uvalues(1), deltaS  * u_s_init, (deltaS^(2)) * u_ss_init, Uvalues(end), deltaS * u_s_final, (deltaS^(2)) * u_ss_final];

    %Define matrix L-----------------------------------------------------------
    L = [0  0  0  0  0 0 0 1;
         0  0  0  0  0 0 1 0;
         0  0  0  0  0 2 0 0;
         1  1  1  1  1 1 1 1;
         7  6  5  4  3 2 1 0;
         42 30 20 12 6 2 0 0];
    %--------------------------------------------------------------------------


    %Define the left hand side of the constrained optimization problem 
    %(derived from application of Lagrange multipliers)------------------------
    UpperBlock = horzcat(PhiTPhi, transpose(L));
    LowerBlock = horzcat(L, zeros(6,6));
    OptMatrix  = vertcat(UpperBlock, LowerBlock);
    %--------------------------------------------------------------------------

    RightSide = vertcat(transpose(Phi)*transpose(Uvalues), transpose(Ksi));
    %This solution has the form [alpha_0, ... ,alpha_7, lambda_0, .. ,lambda_5]
    %where lambda_0,...,lambda_5 denote the Lagrangian multipliers
    reciprocal = rcond(OptMatrix);

    if(reciprocal < eps)
        solutionWithLagrange = pinv(OptMatrix)*RightSide;
    else
        solutionWithLagrange = OptMatrix\RightSide;    
    end

    Coefficients = zeros(1,8);
    for j = 1:8
       Coefficients(1,j) = solutionWithLagrange(j,1); 
    end
    EstimatedUValues = transpose(Phi*transpose(Coefficients));
end
