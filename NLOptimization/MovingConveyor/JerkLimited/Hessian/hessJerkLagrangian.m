function H = hessJerkLagrangian( ...
    y, lambda,...
    w, QL, delta, x_scale, alpha, ... % constraint data: 
    Qrep, J, JUpperBound, con_scale)

        
    x = y * x_scale;             

    nVar = numel(y);

    %% Objective Hessian
    val = QL*x + delta;
    if any(val <= 0)
        error('Objective Hessian undefined: Q*x + delta <= 0.');
    end
    coeff = (val.^(-5/2)) .* (w(:));  % column
    Hobj_x = 0.75 * alpha * (QL' * spdiags(coeff,0,numel(coeff),numel(coeff)) * QL);
    Hobj_y = (x_scale^2) * Hobj_x;

    %% Constraint Hessian 
    lam = lambda.ineqnonlin;
    if isempty(lam)
        Hcon_y = sparse(nVar,nVar);
    else
        q  = Qrep * x;
        u  = J * x;                       % Jx
        invJubSq = 1./(JUpperBound.^2);   % gamma

        % m = lambda * con_scale * gamma
        m = lam .* con_scale .* invJubSq;

        % HA = 2 * J' * diag(m .* q) * J
        HA = 2 * (J' * spdiags(m .* q, 0, numel(m), numel(m)) * J);

        % HB = J' * diag(2*m.*u) * Qrep + transpose(...)
        d = 2 * (m .* u);
        HB = (J' * spdiags(d,0,numel(d),numel(d)) * Qrep) + ...
             (Qrep' * spdiags(d,0,numel(d),numel(d)) * J);

        Hcon_x = HA + HB;
        Hcon_y = (x_scale^2) * Hcon_x;
    end

    %% Symmetrize
    H = Hobj_y + Hcon_y;
    H = 0.5*(H + H');

end

