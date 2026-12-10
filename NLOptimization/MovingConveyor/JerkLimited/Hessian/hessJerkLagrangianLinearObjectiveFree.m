function Hff = hessJerkLagrangianLinearObjectiveFree( ...
    yFree, lambda, assembleY, idxFree, ...objective data:
    w, QL, delta, x_scale, alpha, ... % constraint data: 
    Qrep, J, JUpperBound, con_scale)

    y = assembleY(yFree);
    x = y * x_scale;             % physical control points

    nVar = numel(y);

    %% --- Objective Hessian (exact) ---
    % val = QL*x + delta;
    % if any(val <= 0)
    %     error('Objective Hessian undefined: Q*x + delta <= 0.');
    % end
    % coeff = (val.^(-5/2)) .* (w(:));  % column
    % Hobj_x = 0.75 * alpha * (QL' * spdiags(coeff,0,numel(coeff),numel(coeff)) * QL);
    Hobj_y = 0; %(x_scale^2) * Hobj_x;

    %% --- Constraint Hessian (exact) ---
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

    %% Sum the objective and nonlin inequality Hessians, 
    % ensure the result is symmetric and extract extract 
    % the part corresponding to the free variables
    H = Hobj_y + Hcon_y;
    H = 0.5*(H + H');

    Hff = H(idxFree, idxFree);
end

