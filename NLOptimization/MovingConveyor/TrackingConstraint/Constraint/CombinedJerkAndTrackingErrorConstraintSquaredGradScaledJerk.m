function [c, ceq, gradc, gradceq] = CombinedJerkAndTrackingErrorConstraintSquaredGradScaledJerk( ...
    y, xScale, nConstraints, ...
    Qrep, Qprimerep, Qdoubleprimerep, ...
    Cv, Cq, Cqprime, ...
    CjQ, CjQprime, CjQdoubleprime, ...
    trackingUpperBound, trackingScale, ...
    J, JUpperBound, jerkScale)
%COMBINEDJERKANDTRACKINGERRORCONSTRAINTSQUAREDGRADSCALEDJERK
%
% Generalized squared tracking-error constraint including velocity,
% acceleration and jerk terms.
%
% q        = Qrep*x
% q_prime  = Qprimerep*x
% q_double = Qdoubleprimerep*x
%
% g =
%     Cv            .* sqrt(q)
%   + Cq            .* q
%   + Cqprime       .* q_prime
%   + CjQ           .* q        .* sqrt(q)
%   + CjQprime      .* q_prime  .* sqrt(q)
%   + CjQdoubleprime.* q_double .* sqrt(q)
%
% c = scale*((g./upperBound).^2 - 1)

    %% Scaled optimization variables
    x = y(:) .* xScale(:);

    %% Evaluate q, q', q''
    q = Qrep * x;

    if any(q <= 0)
        warning("Nonpositive values of q obtained in combined nonlinear constraint");
    
        nJerkConstraints = size(J,1);
    
        c = Inf(nConstraints + nJerkConstraints, 1);
        ceq = [];
    
        gradc = zeros(numel(x), nConstraints + nJerkConstraints);
        gradceq = [];
        return;
    end

    q_prime = Qprimerep * x;
    q_doubleprime = Qdoubleprimerep * x;

    t = sqrt(q);

    %% Constraint tracking
    g = ...
        Cv              .* t + ...
        Cq              .* q + ...
        Cqprime         .* q_prime + ...
        CjQ             .* (q .* t) + ...
        CjQprime        .* (q_prime .* t) + ...
        CjQdoubleprime  .* (q_doubleprime .* t);

    c_constraint = (g ./ trackingUpperBound).^2 - 1;
    c_constraint = c_constraint * trackingScale;

    %% Constraint jerk
    Jx = J * x;
    invJubSq = (1./(JUpperBound.^2));
    % Row normalizing 
    c_jerk = jerkScale.*invJubSq.*((Jx).^2).*q - 1;

    c = [c_constraint;c_jerk];
    %% Constraint equality
    ceq = [];

    %% Gradient tracking
    %
    % dg/dx =
    %     diag(w_q)        * Qrep
    %   + diag(w_qprime)   * Qprimerep
    %   + diag(w_qdouble)  * Qdoubleprimerep

    % Guard only for division in the analytical gradient.
    % Mathematically, the derivative of sqrt(q) is singular at q = 0.
    tGrad = t;
    tGrad(tGrad == 0) = eps;

    w_q = ...
        Cq + ...
        Cv ./ (2*tGrad) + ...
        1.5 * CjQ .* t + ...
        (CjQprime .* q_prime + CjQdoubleprime .* q_doubleprime) ./ (2*tGrad);

    w_qprime = ...
        Cqprime + ...
        CjQprime .* t;

    w_qdoubleprime = ...
        CjQdoubleprime .* t;

    s = 2*g ./ (trackingUpperBound.^2);

    gradc_tracking = transpose( ...
          spdiags(s .* w_q,             0, nConstraints, nConstraints) * Qrep ...
        + spdiags(s .* w_qprime,        0, nConstraints, nConstraints) * Qprimerep ...
        + spdiags(s .* w_qdoubleprime,  0, nConstraints, nConstraints) * Qdoubleprimerep );

    %% Chain rule for x = y .* xScale
    gradc_tracking = gradc_tracking .* xScale(:);
    gradc_tracking = gradc_tracking * trackingScale;

    %% Gradient jerk

    % Coefficients for gradient
    a = invJubSq .* 2 .* Jx .* q;   
    b = invJubSq .* (Jx.^2);        

    gradc_jerk = spdiags(a, 0, length(a), length(a))*J + ...
            spdiags(b, 0, length(b), length(b))*Qrep;

    gradc_jerk = transpose(gradc_jerk);

    gradc_jerk = gradc_jerk.*xScale; % Return gradient in y (dc/dy = dc/dx * dx/dy = dc/dx * xScale)
    gradc_jerk = gradc_jerk.*jerkScale;
    % Handle invalid entries, if any
    if any(isnan(gradc_jerk(:))) || any(isinf(gradc_jerk(:)))
        warning('Gradient contained NaNs or Infs — replaced with small values.');
        gradc_jerk(isnan(gradc_jerk) | isinf(gradc_jerk)) = 1e-12;
    end

    %% Assemble
    gradc = [gradc_tracking, gradc_jerk]; % fmincon expectes gradient to have dimensions nVariables x nConstraintsTotal

    %% Gradient equality
    gradceq = [];
end

