function [f, grad, hess] = ObjectiveFunctionIntegralInverseSquaredRootWithScale(y, w, Q, delta, x_scale, alpha)
%FeedMaxObjectiveFunctionCorr - the objective function of the form 
% int(1/(sqrt(q(s)+delta),0,L).
%% DESCRIPTION:
% The delta parameter is introduced to avoid singularities near points 
% where q(s) = 0. The value of the integral is approximated via
% Gauss-Legendre quadrature.
% -------------------------------------------------------------------------
%% INPUT:
% x                     - column vector of control points
% w                     - row vector of Gauss-Legendre weights
% Q                     - numel(w) x numel(x) matrix such that
%                         Q*x is the column vector of spline values 
%                         at Gauss-Legendre nodes
% delta                 - small positive scalar
%                         Used to ensure the aproximation is finite 
%                         at points of zero feedrate
%                         Typically on the order of 1e-12  
% alpha                 - a positive scalar
%                         Scales the objective function g (and its gradient) 
%                         as alpha*g  
% -------------------------------------------------------------------------
%% OUTPUT:
% f                     - objective value
%                         Approximation of alpha*int(1/(sqrt(q(s)+delta)),0,L)             
% grad                  - numel(x) x 1 vector
%                         gradient of f
% hess                  - numel(x) x numel(x) real symmetric matrix
%                         hessian of f  
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    x = y*x_scale;
    val  = Q*x + delta;

    if(any(val<0))
        f = 1e30 + 1e30*sum(max(0,-val));
        if nargout > 1
            grad = zeros(size(y));
        end

        return;
    end

    val_int = 1./sqrt(val);
    % Objective function
    f = dot(w,val_int);
    f = alpha*f;

    if(~isreal(f))
        error("Objective function returned complex result. Increasing lower bound of problem might help")
    end

    % Gradient
    if nargout > 1 % Gradient required
        
        grad = (-0.5*transpose(Q)*((val.^(-3/2)).*transpose(w)));
        grad = alpha*(x_scale).*grad;

        if(any(~isreal(grad)))

            error("Objective function gradient returned complex result. Increasing lower bound of problem might help")
        end

        if nargout >2 % Hessian required
            disp(['ObjectiveFunctionIntegralInverseSquaredRoot.m: ' ...
               'Warning: The hessian of objective ' ...
               'int(0,L,1/(sqrt(q+epsilon))) ' ...
               'is numerically unstable!']);
            
            % Precompute w.*(val.^(-5/2))
            coeff = (val.^(-5/2)).*transpose(w); % 1 x Ns
            
            % Form the Hessian
            hess = 0.75 * (transpose(Q) * diag(coeff) * Q); % size Nc x Nc

            % Enforce symmetry
            hess = (0.5*(transpose(hess)+hess));
            hess = alpha.*(x_scale^2).*hess;
        end
    end
end