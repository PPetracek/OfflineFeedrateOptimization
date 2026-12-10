function nextS = GetNextInterpPointS_C(sqf_curve, T_ipo, lastS)
%GetNextInterpPointS_C - compute toolpath arclength in the next interpolation period
%% PURPOSE: 
%Given a function of squared feedrate dependent on the arc
%length, the period of
%the interpolator and the last interpolated nurbs arc-length parameter, evaluate 
%the arclength parameter in the next interpolator step using Taylor's expansion of the third order
%--------------------------------------------------------------------------
%% INPUT:
%       sqf_curve       - Initialized OPENNURBSwrapper object representing
%                         the nurbs curve desribing the relation of square 
%                         feedrate on arc-length of nurbs_curve
%
%       T_ipo           - Interpolation time period
%       
%       lastS           - arc-length value at the last evaluated time point
%--------------------------------------------------------------------------
%% OUTPUT:    
%       nextS           - next arclegth value obtained by 
%                         3rd order Taylor
%--------------------------------------------------------------------------
%% DESCRIPTION: 
% For implementation details see:
% Rida T. Farouki, Yi-Feng Tsai,
% Exact Taylor series coefficients for variable-feedrate CNC curve interpolators,
% Computer-Aided Design,
% Volume 33, Issue 2,
% 2001,
% Pages 155-165,
% ISSN 0010-4485,
% https://doi.org/10.1016/S0010-4485(00)00085-3.
% (http://www.sciencedirect.com/science/article/pii/S0010448500000853)
% Keywords: Parametric curves; Real-time CNC interpolators; Variable feedrate;
% Taylor series coefficients; Truncation error; Pythagorean-hodograph curves; 
% Feedrate accuracy; Acceleration control; High-speed machining
%--------------------------------------------------------------------------
%% 
    [~, sqf_der] = sqf_curve.DeriveCurve(1,lastS,3);
    
    s_dot         = realsqrt(sqf_der(1,1));
    s_dot2        = (0.5)*sqf_der(1,2);
    
    f_eps = 1e-3; % Units: mm/s
    s_eps = 5e-3; % Units: um
    if(s_dot<f_eps)
        % Taylor expansion around very small feedrates leads to instabilities
        % better to shift the arclength by a predetermined small value
        nextS = lastS + s_eps;
        disp(["Skipping Taylor expansion at length: ", num2str(lastS), " mm"])
    
    else
        s_dot3        = (0.5)*sqf_der(1,3)*s_dot;
        s_dot4        = (0.5)*sqf_der(1,4)*(s_dot^2) + (0.25)*sqf_der(1,3)*sqf_der(1,2); 
        
        nextS = lastS + ... 
                s_dot*T_ipo + ...
                0.5*s_dot2*(T_ipo^2) + ... 
                (1/6)*s_dot3*(T_ipo^3);
                
                % This can be potentially included for a higher order
                % Taylor, but it requires a higher order feedrate curve,
                % which introduces more potential of oscillation
                % Overall, it is not recommended for use, leads to a higher
                % number of setpoints exceeding dynamical constraints.
                % + ...
                % (1/24)*s_dot4*(T_ipo^4);
                % 
        if(nextS<lastS)

            % Reevaluate using a fraction of original T_ipo
            N = 100;
            nextS_ = lastS;

            for i = 1 : N
                nextS_ = GetNextInterpPointS_C(sqf_curve, T_ipo/N, nextS_);
            end

            if nextS_>lastS
                nextS = nextS_;
                fprintf("Avoided instability by locally decreasing T_ipo at s = %.4f mm\n", lastS)
            else
                % Fallback on moving out of the instable region
                fprintf("Predicted decreasing length parameter at s: %.4f mm \n", lastS);
                nextS = lastS + s_eps;
            end
        end
    end
end