function integral_val = chebyshev_integral_vec(n, x)
    % Vectorized computation of the integral of Chebyshev polynomial T_n(x) from -1 to x
    % n: Column vector of polynomial degrees (size: n_terms x 1)
    % x: Row vector of x values (size: 1 x num_x)
    
    x = x(:)'; % Ensure x is row vector for broadcasting
    n = n(:);  % Ensure n is column vector

    % Initialize output matrix (size: n_terms x num_x)
    integral_val = zeros(length(n), length(x));

    % Compute integrals based on n values
    integral_val(n == 0, :) = x + 1;  % Integral of T_0(x)
    integral_val(n == 1, :) = (x.^2 - (-1).^2) / 2;  % Integral of T_1(x)
    
    % Compute for n >= 2 using vectorized recurrence relation
    mask = n >= 2;  % Logical mask for valid n values
    valid_n = n(mask);  % Only valid n values (size: num_valid_n x 1)
    
    % Use vectorized formula
    cos_vals_plus = cos((valid_n + 1) .* acos(x)); % (num_valid_n x num_x)
    cos_vals_minus = cos((valid_n - 1) .* acos(x)); % (num_valid_n x num_x)
    
    integral_val(mask, :) = (1 ./ (2 * (valid_n + 1))) .* real(cos_vals_plus) ...
                          - (1 ./ (2 * (valid_n - 1))) .* real(cos_vals_minus) ...
                          - (-1).^valid_n ./ (valid_n.^2 - 1);
end

