function [u] = ApproximateUForS(fcn_arclength, fcn_dsdu, s, u0)
%APPROXIMATEUFORS Find the approximate solution to l(u) = s using
%Newton-Rhapson
%% INPUT:
% fcn_arclength:    Function that evaluates arclength based on curve
%                   parameter
% fcn_dsdu:         Evaluates the derivative of ds/du at curve parameter
% s                 Target arclength value
% u0                Initial point estimate
% -------------------------------------------------------------------------
%% OUTPUT:
% u                 Estimated root of the equation fcn_arclength(u) = s
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    opts.return_all = false;
    opts.tol = 10^-13;
    fcn_root = @(u)(fcn_arclength(u)-s);
    u = newtons_method(fcn_root, fcn_dsdu, u0, opts);
    
    if(isempty(u))
        error("AproximateUForS: Failed to find solution!");
    end
end

