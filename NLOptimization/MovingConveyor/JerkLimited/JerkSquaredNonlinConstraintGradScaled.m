function [c, ceq, gradc, gradceq] = JerkSquaredNonlinConstraintGradScaled(x, xScale, Qrep, J, JUpperBound, scale)
    %% Nonlinear inequality
    x = x*xScale; % Compute the constraints in physical units

    q = Qrep * x;
    Jx = J * x;
    invJubSq = (1./(JUpperBound.^2));
    % Row normalizing 
    c = scale.*invJubSq.*((Jx).^2).*q - 1;
    
    %% Nonlinear equality constraints - empty in this case
    ceq = [];

    %% Nonlinear inequality gradient
    
    % Coefficients for gradient
    a = invJubSq .* 2 .* Jx .* q;   
    b = invJubSq .* (Jx.^2);        

    gradc = spdiags(a, 0, length(a), length(a))*J + ...
            spdiags(b, 0, length(b), length(b))*Qrep;

    gradc = transpose(gradc);

    gradc = gradc.*xScale; % Return gradient in y (dc/dy = dc/dx * dx/dy = dc/dx * xScale)
    gradc = gradc.*scale;
    % Handle invalid entries, if any
    if any(isnan(gradc(:))) || any(isinf(gradc(:)))
        warning('Gradient contained NaNs or Infs — replaced with small values.');
        gradc(isnan(gradc) | isinf(gradc)) = 1e-12;
    end
    %% Nonlinear equality gradient
    % No nonlinear equalities are used
    gradceq = [];


end