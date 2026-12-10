function Hff = hessLagrangianFreeJerk( ...
    yFree, lambda, assembleY, idxFree, ...
    w, QL, delta, x_scale, alpha, ...     % objective data    
    Qrep, Qprimerep, Qdoubleprimerep, ...  % q, q', q'' reps
    Cv, Cq, Cqprime, ...                   % velocity + acceleration coeffs
    CjQ, CjQprime, CjQdoubleprime, ...      % jerk coeffs
    upperBound, con_scale ...              % constraint data
    )

    % Full scaled decision vector y and unscaled x
    y = assembleY(yFree);
    x = y * x_scale;   % scalar scaling in your code

    nVar = numel(y);

    %% ---- Objective Hessian (w.r.t x), then map to y ----
    val = QL*x + delta;

    if any(val <= 0)
        Hobj = sparse(nVar,nVar);
    else
        coeff = (val.^(-5/2)) .* (w(:));
        Hobj_x = 0.75 * alpha * ...
            (QL' * spdiags(coeff,0,numel(coeff),numel(coeff)) * QL);

        Hobj = (x_scale^2) * Hobj_x;
    end

    %% ---- Constraint Hessian: use lambda.ineqnonlin ----
    lam = lambda.ineqnonlin;

    if isempty(lam)
        Hcon = sparse(nVar,nVar);
    else
        q = Qrep*x;

        if any(q <= 0)
            Hcon = sparse(nVar,nVar);
        else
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

            % m_k = lambda_k * con_scale * 2 / upperBound_k^2
            m = lam .* con_scale .* (2 ./ (upperBound.^2));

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
                spdiags(g_q,   0, numel(g_q),   numel(g_q))   * Qrep + ...
                spdiags(g_qp,  0, numel(g_qp),  numel(g_qp))  * Qprimerep + ...
                spdiags(g_qpp, 0, numel(g_qpp), numel(g_qpp)) * Qdoubleprimerep;

            %% Term 1: Jg' * diag(m) * Jg
            H1 = Jg' * spdiags(m,0,numel(m),numel(m)) * Jg;

            %% Second derivatives of g wrt q, q', q''
            %
            % g_qq:
            %   d²g/dq²
            %
            % g_qqp:
            %   d²g/(dq dq')
            %
            % g_qqpp:
            %   d²g/(dq dq'')

            g_qq = ...
                -Cv ./ (4*(q.^(3/2))) + ...
                0.75 * CjQ ./ t - ...
                (CjQprime .* qp + CjQdoubleprime .* qpp) ./ (4*(q.^(3/2)));

            g_qqp = ...
                CjQprime ./ (2*t);

            g_qqpp = ...
                CjQdoubleprime ./ (2*t);

            %% Term 2: sum_k m_k*g_k*Hessian(g_k)
            d_qq   = m .* g .* g_qq;
            d_qqp  = m .* g .* g_qqp;
            d_qqpp = m .* g .* g_qqpp;

            H2_qq = ...
                Qrep' * spdiags(d_qq,0,numel(d_qq),numel(d_qq)) * Qrep;

            H2_qqp = ...
                Qrep'      * spdiags(d_qqp,0,numel(d_qqp),numel(d_qqp)) * Qprimerep + ...
                Qprimerep' * spdiags(d_qqp,0,numel(d_qqp),numel(d_qqp)) * Qrep;

            H2_qqpp = ...
                Qrep'            * spdiags(d_qqpp,0,numel(d_qqpp),numel(d_qqpp)) * Qdoubleprimerep + ...
                Qdoubleprimerep' * spdiags(d_qqpp,0,numel(d_qqpp),numel(d_qqpp)) * Qrep;

            H2 = H2_qq + H2_qqp + H2_qqpp;

            Hcon_x = H1 + H2;
            Hcon = (x_scale^2) * Hcon_x;
        end
    end

    %% ---- Total Hessian and extract free-free block ----
    H = Hobj + Hcon;

    % Enforce symmetry
    H = 0.5*(H + H');

    Hff = H(idxFree, idxFree);
end

