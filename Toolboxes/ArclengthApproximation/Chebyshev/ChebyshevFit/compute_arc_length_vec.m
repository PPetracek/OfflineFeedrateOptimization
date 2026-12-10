function arc_length = compute_arc_length_vec(coeffs, x)
    % Compute the integral of a Chebyshev polynomial given by coeffs from -1 to x
    % for an array of values x.
    
    x = x(:)';  % Ensure x is a row vector for broadcasting
    n_terms = numel(coeffs);
    
    % Precompute Chebyshev integral values for all n and all x in one matrix
    n = (0:n_terms-1)';  % Column vector of indices
    integral_vals = chebyshev_integral_vec(n, x); % Matrix of size (n_terms, length(x))
    
    % Compute arc lengths via matrix-vector multiplication
    arc_length = coeffs(:)' * integral_vals; % Result is a row vector

    % Convert back to column vector to match expected output format
    arc_length = arc_length(:);
end

