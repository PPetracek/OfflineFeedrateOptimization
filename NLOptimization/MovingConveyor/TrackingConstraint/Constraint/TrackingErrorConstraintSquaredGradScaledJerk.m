function [c, ceq, gradc, gradceq] = TrackingErrorConstraintSquaredGradScaledJerk( ...
    y, xScale, nConstraints, ...
    Qrep, Qprimerep, Qdoubleprimerep, ...
    Cv, Cq, Cqprime, ...
    CjQ, CjQprime, CjQdoubleprime, ...
    upperBound, scale)
%TRACKINGERRORCONSTRAINTSQUAREDGRADSCALEDJERK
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

    if any(q < 0)
        warning("Negative values of q obtained in tracking error nonlinear constraint");

        c = Inf(nConstraints, 1);
        ceq = [];

        gradc = zeros(numel(x), nConstraints);
        gradceq = [];
        return;
    end

    q_prime = Qprimerep * x;
    q_doubleprime = Qdoubleprimerep * x;

    t = sqrt(q);

    %% Constraint value
    g = ...
        Cv              .* t + ...
        Cq              .* q + ...
        Cqprime         .* q_prime + ...
        CjQ             .* (q .* t) + ...
        CjQprime        .* (q_prime .* t) + ...
        CjQdoubleprime  .* (q_doubleprime .* t);

    c = (g ./ upperBound).^2 - 1;
    c = c * scale;

    ceq = [];

    %% Gradient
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

    s = 2*g ./ (upperBound.^2);

    gradc = transpose( ...
          spdiags(s .* w_q,             0, nConstraints, nConstraints) * Qrep ...
        + spdiags(s .* w_qprime,        0, nConstraints, nConstraints) * Qprimerep ...
        + spdiags(s .* w_qdoubleprime,  0, nConstraints, nConstraints) * Qdoubleprimerep );

    %% Chain rule for x = y .* xScale
    gradc = gradc .* xScale(:);
    gradc = gradc * scale;

    gradceq = [];
end

