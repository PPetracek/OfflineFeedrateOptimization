function u_values = evaluate_u_of_s_optimized(l_values, segments)
    % l_values: Vector of arclength values at which to evaluate u(s)
    % segments: Struct array of segment structures containing the Chebyshev polynomial coefficients (and integral coefficients)
    % u_values: Evaluated u(s) values for each arclength in l_values
    
    u_values = zeros(size(l_values));
    num_segments = length(segments);
    
    % Extract segment boundaries and precompute scale factors
    s_start = [segments.s_start];
    s_end = [segments.s_end];
    scales = (s_end - s_start) / 2;
    
    % Vectorized segment identification
    segment_indices = discretize(l_values, s_start);
    
    % Ensure values at upper boundary are correctly assigned
    segment_indices(isnan(segment_indices)) = num_segments;
    

    % Evaluate u(s) for each l_value
    for j = 1:num_segments
        % Get indices of values belonging to segment j
        idx = segment_indices == j;
        if ~any(idx), continue; end
        
        % Extract values for this segment
        l_subset = l_values(idx);
        coeffs = segments(j).coeffs;
        u_start = segments(j).u_start;
        scale = scales(j);
        
        % Map the arclength value to the parameter space [-1, 1]
        x = 2 * (l_subset - s_start(j)) / (s_end(j) - s_start(j)) - 1;
        
        % Evaluate the Chebyshev polynomial integral at x
        u_values(idx) = u_start + scale * compute_arc_length_vec(coeffs, x);
    end

    % % Compute u(s) using a loop only for function calls
    % for i = 1:length(l_values)
    %     j = segment_indices(i);
    % 
    %     % Map arclength value to parameter space [-1, 1]
    %     x = 2 * (l_values(i) - s_start(j)) / (s_end(j) - s_start(j)) - 1;
    % 
    %     % Evaluate arc length integral (non-vectorized)
    %     u_values(i) = segments(j).u_start + scales(j) * compute_arc_length(segments(j).coeffs, x);
    % end
end

