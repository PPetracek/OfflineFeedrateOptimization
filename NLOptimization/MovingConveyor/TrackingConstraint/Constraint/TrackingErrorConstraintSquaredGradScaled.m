function [c, ceq, gradc, gradceq] = TrackingErrorConstraintSquaredGradScaled(y, xScale, nConstraints,  Qrep, Qprimerep, Cv, Cq, Cqprime, upperBound, scale)
%TRACKINGERRORCONSTRAINTGRAD Provide gradients and constraints
%   Detailed explanation goes here
%% INPUT:
% x
% xScale
% Qrep
% QPrimerep
% Cv
% Cq
% Cqprime
% upperBound
% -------------------------------------------------------------------------
    %% Nonlinear inequality
    x = y*xScale;
    
    q = Qrep*x;
    if(any(q<0))
        warning("Negative values of q obtained in tracking error nl constraint");
        c = Inf(size(q));
        ceq = [];
        gradc = zeros(numel(x),size(Qrep,1));
        gradceq = [];
        return;
    end
    q_prime = Qprimerep*x;
    t = sqrt(q);
    
    g = Cv.*t + Cq.*q + Cqprime.*q_prime;
    c = (g./upperBound).^2-1;
    c = c*scale;
    %% Nonlinear equality constraints - empty in this case
    ceq = [];

    %% Nonlinear inequality gradient
    a = Cq + Cv./(2*t);
    s = 2*g./(upperBound.^2);

    % The transpose is used because fmincon expects NVars * NConstraints    
    gradc = transpose(spdiags(s.*a,0,nConstraints,nConstraints)*Qrep + ...
                      spdiags(s.*Cqprime,0,nConstraints,nConstraints)*Qprimerep);
    
    % Alternatively (this is exactly the same, just without the use of spdiags)
    % G = (Qrep .* (s.*a)) + (Qprimerep .* (s.*Cqprime));
    % gradc = G.';   % works because MATLAB broadcasts row vectors across columns
    
    % Scale with respect to the optimization variable y using chain rule
    gradc = gradc.*xScale;
    gradc = gradc.*scale;
    %% Nonlinear equalities gradient - empty in this case
    gradceq = [];
end

