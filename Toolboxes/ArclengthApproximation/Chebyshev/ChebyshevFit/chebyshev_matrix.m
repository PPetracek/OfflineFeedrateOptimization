function T = chebyshev_matrix(x, deg)
    % x is a column vector of normalized points in [-1, 1]
    % deg is the maximum degree of Chebyshev polynomials
    n = length(x);
    T = zeros(n, deg + 1);

    % First two Chebyshev polynomials
    T(:,1) = ones(n,1);           % T0(x) = 1
    if deg >= 1
        T(:,2) = x;               % T1(x) = x
    end

    % Recursively generate higher-degree polynomials
    for k = 2:deg
        T(:,k+1) = 2 * x .* T(:,k) - T(:,k-1);  % Tn(x) = 2x Tn-1(x) - Tn-2(x)
    end
end

