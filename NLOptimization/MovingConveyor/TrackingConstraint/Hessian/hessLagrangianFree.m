function Hff = hessLagrangianFree( ...
    yFree, lambda, assembleY, idxFree, ...
    w, QL, delta, x_scale, alpha, ...     % objective data    
    Qrep, Qprimerep, Cv, Cq, Cqprime, upperBound, con_scale ... % constraint data
    )

    % Full scaled decision vector y and unscaled x
    y = assembleY(yFree);
    x = y * x_scale;   % scalar scaling in your code

    nVar = numel(y);

    %% ---- Objective Hessian (w.r.t x), then map to y ----
    val = QL*x + delta;
    % You already guard val<0 in objective; for Hessian you must avoid blowups
    % Keep it consistent with how you want to handle feasibility.
    if any(val <= 0)
        % Return something benign; feasibility mode should push away anyway.
        Hobj = sparse(nVar,nVar);
    else
        coeff = (val.^(-5/2)) .* (w(:));  % column
        Hobj_x = 0.75 * alpha * (QL' * spdiags(coeff,0,numel(coeff),numel(coeff)) * QL);
        Hobj   = (x_scale^2) * Hobj_x;
    end

    %% ---- Constraint Hessian: use lambda.ineqnonlin ----
    lam = lambda.ineqnonlin;   % size nConstraints x 1
    if isempty(lam)
        Hcon = sparse(nVar,nVar);
    else
        q = Qrep*x;
        if any(q <= 0)
            % Same story: avoid invalid sqrt / q^(-3/2) in Hessian
            Hcon = sparse(nVar,nVar);
        else
            qp = Qprimerep*x;
            t  = sqrt(q);

            g = Cv.*t + Cq.*q + Cqprime.*qp;

            % m_k = lambda_k * con_scale * 2 / ub^2
            m = lam .* con_scale .* (2 ./ (upperBound.^2));

            % Build Jg (Jacobian of g w.r.t x): rows are gradients
            a = Cq + Cv./(2*t);  % your 'a'
            Jg = spdiags(a,0,numel(a),numel(a))*Qrep + ...
                 spdiags(Cqprime,0,numel(Cqprime),numel(Cqprime))*Qprimerep;

            % Term 1: Jg' * diag(m) * Jg
            H1 = Jg' * spdiags(m,0,numel(m),numel(m)) * Jg;

            % Term 2: Qrep' * diag(d) * Qrep
            d = m .* g .* Cv .* ( -1 ./ (4*(q.^(3/2))) );
            H2 = Qrep' * spdiags(d,0,numel(d),numel(d)) * Qrep;

            Hcon_x = H1 + H2;
            Hcon   = (x_scale^2) * Hcon_x;
        end
    end

    %% ---- Total Hessian and extract free-free block ----
    H = Hobj + Hcon;

    % Enforce symmetry 
    H = 0.5*(H + H');

    Hff = H(idxFree, idxFree);
end

