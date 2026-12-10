function [f, grad, hess] = ObjectiveFunctionIntegralOfQ(y, w, x_scale, alpha)
%OBJECTIVEFUNCTIONINTEGRALOFQ The objective of tthe form
%   int(q(s),0,L)
%% INPUT:
%
%
%
%
%
% -------------------------------------------------------------------------
%% OUTPUT:
%
%
%
%
%
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    
    x = y*x_scale;
    f = alpha*w*x;

    if nargout > 1 % Gradient required

        % df/dy = df/dx**dx/dy = (alpha*w)*x_scale
        grad = alpha*w(:)*x_scale;
    end

    if nargout > 2 % Hessian required
        

        hess = sparse(numel(y),numel(y));
    end
    
end

