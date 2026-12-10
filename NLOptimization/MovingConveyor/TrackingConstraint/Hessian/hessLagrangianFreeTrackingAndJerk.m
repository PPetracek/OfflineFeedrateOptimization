function Hff = hessLagrangianFreeTrackingAndJerk( ...
    yFree, lambda, assembleY, idxFree, ...
    w, QL, delta, x_scale, alpha, ...          % objective data    
    Qrep, Qprimerep, Qdoubleprimerep, ...       % q, q', q'' reps
    Cv, Cq, Cqprime, ...                        % velocity + acceleration coeffs
    CjQ, CjQprime, CjQdoubleprime, ...          % jerk terms in tracking constraint
    trackingUpperBound, trackingScale, ...      % tracking constraint data
    J, JUpperBound, jerkScale ...               % jerk constraint data
    )
%HESSLAGRANGIANFREETRACKINGANDJERK
%
% Hessian of the Lagrangian for the reduced nonlinear feedrate optimization
% problem with both:
%
%   1) squared tracking-error constraint including jerk
%   2) squared jerk constraint
%
% Constraint order is assumed to be:
%
%   c = [c_tracking; c_jerk]
%
% where
%
%   c_tracking = trackingScale*((g./trackingUpperBound).^2 - 1)
%
% and
%
%   c_jerk = jerkScale*((J*x).^2 .* q ./ JUpperBound.^2 - 1)
%
% The Hessian is returned only for the free-free block.

    %% Full scaled decision vector y and physical control vector x
    y = assembleY(yFree);
    y = y(:);

    nVar = numel(y);

    % Support both scalar and vector x_scale.
    if isscalar(x_scale)
        x = y * x_scale;
        scaleHessian = @(Hx) (x_scale^2) * Hx;
    else
        x_scale = x_scale(:);
        assert(numel(x_scale) == nVar, ...
            "x_scale must be scalar or have one value per full decision variable.");

        x = y .* x_scale;
        Dscale = spdiags(x_scale, 0, nVar, nVar);
        scaleHessian = @(Hx) Dscale * Hx * Dscale;
    end

    %% Dimensions

    nTrackingConstraints = size(Qrep, 1);
    nJerkConstraints = size(J, 1);

    assert(size(Qprimerep,1) == nTrackingConstraints);
    assert(size(Qdoubleprimerep,1) == nTrackingConstraints);

    assert(numel(Cv) == nTrackingConstraints);
    assert(numel(Cq) == nTrackingConstraints);
    assert(numel(Cqprime) == nTrackingConstraints);
    assert(numel(CjQ) == nTrackingConstraints);
    assert(numel(CjQprime) == nTrackingConstraints);
    assert(numel(CjQdoubleprime) == nTrackingConstraints);
    assert(numel(trackingUpperBound) == nTrackingConstraints);

    % This version assumes the jerk constraint uses the same q rows as the
    % tracking constraint.
    assert(nJerkConstraints == nTrackingConstraints, ...
        "This implementation assumes size(J,1) == size(Qrep,1). If not, pass a separate QjerkRep.");

    assert(numel(JUpperBound) == nJerkConstraints);

    trackingUpperBound = trackingUpperBound(:);
    JUpperBound = JUpperBound(:);

    Cv = Cv(:);
    Cq = Cq(:);
    Cqprime = Cqprime(:);
    CjQ = CjQ(:);
    CjQprime = CjQprime(:);
    CjQdoubleprime = CjQdoubleprime(:);

    %% Objective Hessian

    val = QL*x + delta;

    if any(val <= 0)
        % Same convention as your tracking Hessian: avoid blowup and let
        % feasibility handling move the iterate away.
        Hobj_y = sparse(nVar, nVar);
    else
        coeff = (val.^(-5/2)) .* w(:);

        Hobj_x = 0.75 * alpha * ...
            (QL' * spdiags(coeff, 0, numel(coeff), numel(coeff)) * QL);

        Hobj_y = scaleHessian(Hobj_x);
    end

    %% Split nonlinear multipliers

    lam = lambda.ineqnonlin;

    if isempty(lam)
        Htracking_y = sparse(nVar, nVar);
        Hjerk_y = sparse(nVar, nVar);
    else
        lam = lam(:);

        expectedNLambda = nTrackingConstraints + nJerkConstraints;

        assert(numel(lam) == expectedNLambda, ...
            "lambda.ineqnonlin has wrong length. Expected %d entries: %d tracking + %d jerk.", ...
            expectedNLambda, nTrackingConstraints, nJerkConstraints);

        lamTracking = lam(1:nTrackingConstraints);
        lamJerk = lam(nTrackingConstraints+1:end);

        %% Shared q evaluation

        q = Qrep*x;

        if any(q <= 0)
            % Avoid invalid sqrt and singular q^(-3/2).
            Htracking_y = sparse(nVar, nVar);
            Hjerk_y = sparse(nVar, nVar);
        else
            %% ============================================================
            %  Tracking constraint Hessian contribution
            % =============================================================

            qp  = Qprimerep*x;
            qpp = Qdoubleprimerep*x;

            t = sqrt(q);

            %% Tracking expression g

            g = ...
                Cv              .* t + ...
                Cq              .* q + ...
                Cqprime         .* qp + ...
                CjQ             .* (q   .* t) + ...
                CjQprime        .* (qp  .* t) + ...
                CjQdoubleprime  .* (qpp .* t);

            % For:
            %
            % c_i = trackingScale*((g_i/ub_i)^2 - 1)
            %
            % Hessian contribution uses:
            %
            % m_i = lambda_i * trackingScale * 2 / ub_i^2
            mTracking = lamTracking .* trackingScale .* ...
                (2 ./ (trackingUpperBound.^2));

            %% First derivatives of g wrt q, q', q''

            g_q = ...
                Cq + ...
                Cv ./ (2*t) + ...
                1.5 * CjQ .* t + ...
                (CjQprime .* qp + CjQdoubleprime .* qpp) ./ (2*t);

            g_qp = ...
                Cqprime + ...
                CjQprime .* t;

            g_qpp = ...
                CjQdoubleprime .* t;

            %% Jacobian of g wrt x

            Jg = ...
                spdiags(g_q,   0, nTrackingConstraints, nTrackingConstraints) * Qrep + ...
                spdiags(g_qp,  0, nTrackingConstraints, nTrackingConstraints) * Qprimerep + ...
                spdiags(g_qpp, 0, nTrackingConstraints, nTrackingConstraints) * Qdoubleprimerep;

            %% Term 1: Jg' * diag(mTracking) * Jg

            H1_tracking = ...
                Jg' * spdiags(mTracking, 0, nTrackingConstraints, nTrackingConstraints) * Jg;

            %% Second derivatives of g wrt q, q', q''

            g_qq = ...
                -Cv ./ (4*(q.^(3/2))) + ...
                0.75 * CjQ ./ t - ...
                (CjQprime .* qp + CjQdoubleprime .* qpp) ./ (4*(q.^(3/2)));

            g_qqp = ...
                CjQprime ./ (2*t);

            g_qqpp = ...
                CjQdoubleprime ./ (2*t);

            %% Term 2: sum_i m_i*g_i*Hessian(g_i)

            d_qq   = mTracking .* g .* g_qq;
            d_qqp  = mTracking .* g .* g_qqp;
            d_qqpp = mTracking .* g .* g_qqpp;

            H2_qq = ...
                Qrep' * spdiags(d_qq, 0, nTrackingConstraints, nTrackingConstraints) * Qrep;

            H2_qqp = ...
                Qrep'      * spdiags(d_qqp, 0, nTrackingConstraints, nTrackingConstraints) * Qprimerep + ...
                Qprimerep' * spdiags(d_qqp, 0, nTrackingConstraints, nTrackingConstraints) * Qrep;

            H2_qqpp = ...
                Qrep'            * spdiags(d_qqpp, 0, nTrackingConstraints, nTrackingConstraints) * Qdoubleprimerep + ...
                Qdoubleprimerep' * spdiags(d_qqpp, 0, nTrackingConstraints, nTrackingConstraints) * Qrep;

            Htracking_x = H1_tracking + H2_qq + H2_qqp + H2_qqpp;

            Htracking_y = scaleHessian(Htracking_x);

            %% ============================================================
            %  Jerk constraint Hessian contribution
            % =============================================================

            u = J*x;                        % Jx
            invJubSq = 1 ./ (JUpperBound.^2);

            % For:
            %
            % c_i = jerkScale*((u_i^2*q_i)/JUpperBound_i^2 - 1)
            %
            % Hessian contribution uses:
            %
            % m_i = lambda_i * jerkScale / JUpperBound_i^2
            mJerk = lamJerk .* jerkScale .* invJubSq;

            % First Hessian part:
            %
            % 2*q_i*J_i'*J_i
            Hjerk_A = ...
                2 * (J' * spdiags(mJerk .* q, 0, nJerkConstraints, nJerkConstraints) * J);

            % Mixed part:
            %
            % 2*u_i*(J_i'*Q_i + Q_i'*J_i)
            d = 2 * (mJerk .* u);

            Hjerk_B = ...
                J'    * spdiags(d, 0, nJerkConstraints, nJerkConstraints) * Qrep + ...
                Qrep' * spdiags(d, 0, nJerkConstraints, nJerkConstraints) * J;

            Hjerk_x = Hjerk_A + Hjerk_B;

            Hjerk_y = scaleHessian(Hjerk_x);
        end
    end

    %% Total Hessian and free-free block

    H = Hobj_y + Htracking_y + Hjerk_y;

    H = 0.5 * (H + H');

    Hff = H(idxFree, idxFree);
end

