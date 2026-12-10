function arc_length = compute_arc_length(coeffs, x)
    % segments: A cell array containing the Chebyshev polynomial coefficients
    % x: The parameter value (arc length) at which we want to evaluate the arc length
    
    arc_length = 0;  % Initialize arc length
    
    % Loop through each term and integrate it
    n_terms = numel(coeffs);
    for n = 1:n_terms
        % Compute the integral of each Chebyshev polynomial T_n(x)
        arc_length = arc_length + coeffs(n) * chebyshev_integral(n-1, x);
    end    
end

