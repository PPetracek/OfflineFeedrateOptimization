function [Uvalues,Lvalues] = AdaptiveSimpsonCurvatureForNurbs_C(nurbs_curve, a, b, epsilon, maxRecursionDepth, initialLength)
%AdaptiveSimpsonForNurbs_C - eval arc-length using adaptive Simpson rule
%% PURPOSE:
% Given a NURBS curve, and start and end parameters of its segment,
% evaluate the arc-length of this segment using and adaptive Simpson's rule
% -------------------------------------------------------------------------
%% INPUT:   
% nurbs_curve       - Initialized OPENNURBSwrapper object representing 
%                     the NURBS CURVE 
% a                 - left endpoint of the interval on which we seek 
%                     to approximate the arc length
% b                 - right endpoint of the interval on which we seek 
%                     to approximate the arc length 
% epsilon           - tolerance parameter
% maxRecursionDepth - maximal depth of recursion of this method
% initialLength     - length of nurbs_curve up to the left endpoint a  
% -------------------------------------------------------------------------
%% OUTPUT:  
% [Uvalues, Lvalues] -  pair of one dimensional vectors
% Uvalues            - values of the NURBS parameter at which the 
%                      approximate lengths of nurbs_curve are estimated by
%                      AdaptiveSimpsonAux_C
% Lvalues            - approximate arclengths of nurbs_curve
%                      evaluated at the points of subdivision of [a,b] as
%                      they are calculated by AdaptiveSimpsonAux_C
% -------------------------------------------------------------------------
%% SOURCE:
% Common knowledge
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    c = (a+b)/2;
    h = (b-a);

    [result,nrbs_der] = nurbs_curve.DeriveCurve(3, [a, b, c], 2);

    f_a = sqrt(nrbs_der(1,2,1)^(2) + nrbs_der(2,2,1)^(2) + nrbs_der(3,2,1)^(2));    
    f_b = sqrt(nrbs_der(1,2,2)^(2) + nrbs_der(2,2,2)^(2) + nrbs_der(3,2,2)^(2));
    f_c = sqrt(nrbs_der(1,2,3)^(2) + nrbs_der(2,2,3)^(2) + nrbs_der(3,2,3)^(2));
    S = (h/6)*(f_a + 4*f_c + f_b);

    Uvalues = zeros(1,2^(20));
    Lvalues = zeros(1,2^(20));
    numberOfInputs = 1;

    Uvalues(1,numberOfInputs) = a;
    Lvalues(1,numberOfInputs) = initialLength;

    [Uvalues, Lvalues, numberOfInputs] = AdaptiveSimpsonCurvatureAux_C(nurbs_curve, a, b, epsilon, S, f_a, f_b, f_c, maxRecursionDepth, Uvalues, Lvalues, numberOfInputs);

    Uvalues = Uvalues(1,1:numberOfInputs);
    Lvalues = Lvalues(1,1:numberOfInputs);
end

