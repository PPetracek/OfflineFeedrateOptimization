function [Uvalues, Lvalues, numberOfInputs] = AdaptiveSimpsonAux_C(nurbs_curve, a, b, epsilon, S, f_a, f_b, f_c, bottom, Uvalues, Lvalues,numberOfInputs)
%AdaptiveSimpsonAux_C - aux method for AdaptiveSimpsonForNurbs
%% PURPOSE:
% Split current interval into two halves, estimate Simpson rule error.
% If this error exceeds given tolerance, call itself on both halves of the
% interval.
% -------------------------------------------------------------------------
%% INPUT:    
% nurbs_curve             - Initialized OPENNURBSwrapper object 
%                           representing the NURBS CURVE whose arclength 
%                           we aim to approximate 
% a                       - left endpoint of the interval on which 
%                           we approximate the arc length 
% b                       - right endpoint of the interval on which 
%                           we approximate the arc length  
% epsilon                 - tolerance parameter
% S                       - approximation of arc length 
%                           on the interval [a,b] 
% f_a, f_b, f_c           - values of nurbs_curve_derivative at 
%                           a,b and c respectively
% bottom                  - current level of recurrence
% -------------------------------------------------------------------------
%% OUTPUT:   
% length                  - the approximate length of the nurbs_curve 
%                           on [a,b] calculated to the tolerance of epsilon 
% -------------------------------------------------------------------------
%% SOURCE:
% Common knowledge
% -------------------------------------------------------------------------
%% COMMENTS:
% The magical constant comes from error analysis. The exact value is 15 
%(see J.N. Lyness (1969), 
% "Notes on the adaptive Simpson quadrature routine", Journal of the ACM, 
% 16 (3): 483–495, 
%doi:10.1145/321526.321537)
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    c = (a+b)/2; h = b-a;
    d = (a+c)/2; e = (c+b)/2;

    [~,nrbs_der] = nurbs_curve.DeriveCurve(2, [d, e], 2);

    f_d = sqrt(nrbs_der(1,2,1)^(2) + nrbs_der(2,2,1)^(2) + nrbs_der(3,2,1)^(2));
    f_e = sqrt(nrbs_der(1,2,2)^(2) + nrbs_der(2,2,2)^(2) + nrbs_der(3,2,2)^(2));
    SLeft  = (h/12)*(f_a + 4*f_d + f_c);
    SRight = (h/12)*(f_c + 4*f_e + f_b);

    S2 = SLeft + SRight;
    if(bottom <= 1 || abs(S2-S)<= (10*epsilon)) 
        numberOfInputs = numberOfInputs+1;
        %Set the value of the NURBS parameter as the rightend value 
        %of the currently evaluated interval
        Uvalues(1,numberOfInputs) = b;
        %Set the value of the cummulative summation of arclength as the 
        %last evaluated value plus the length of the currently evaluated 
        %interval.
        Lvalues(1,numberOfInputs) = Lvalues(1,numberOfInputs-1)+ S2;

        % if(bottom<=1)
        %     warning("AdaptiveSimpsonAux_C.m: Ran out of recursion depth! Results will most probably be skewed!");
        % end

        return;
    else
        %Evaluate left side before right side. This way the Uvalues and
        %Lvalues are ordered in an increasing order
        [Uvalues,Lvalues,numberOfInputs] = AdaptiveSimpsonAux_C(nurbs_curve, a, c, epsilon/2, SLeft,   f_a, f_c, f_d, bottom-1, Uvalues, Lvalues,numberOfInputs); 
        [Uvalues,Lvalues,numberOfInputs] = AdaptiveSimpsonAux_C(nurbs_curve, c, b, epsilon/2, SRight,  f_c, f_b, f_e, bottom-1, Uvalues, Lvalues,numberOfInputs);
        return;
    end
end