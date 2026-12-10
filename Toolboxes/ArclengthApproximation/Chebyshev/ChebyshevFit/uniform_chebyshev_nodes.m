function u_nodes = uniform_chebyshev_nodes(knots, degree, nodes_per_span, l)
    % UNIFORM_CHEBYSHEV_NODES places a fixed number of Chebyshev nodes in each knot span.
    %
    % INPUT:
    %   knots         - Knot vector defining spans
    %   degree        - Degree of the B-spline basis functions
    %   nodes_per_span - Fixed number of Chebyshev nodes per span
    %
    % OUTPUT:
    %   u_nodes       - Parameter values for fitting
    
    num_spans = length(knots) - (degree + 1);
    if num_spans <= 0
        error("Invalid input: Number of spans must be positive.");
    end

    min_number_of_nodes_per_unit_length = 20;
    min_total_number_of_nodes = 56;
    
    % Ensure that the node density with respect to arclength is sufficient
    % This is critical for long curves
    if (num_spans*nodes_per_span < min_number_of_nodes_per_unit_length*l)     

        nodes_per_span = round(min_number_of_nodes_per_unit_length*l/num_spans);
    end

    % If there are too few spans for efficient sampling
    % set the number of nodes to a set minimal amount
    if (num_spans*nodes_per_span < min_total_number_of_nodes)
      
        nodes_per_span = round(min_total_number_of_nodes/num_spans);
    end


    total_nodes = num_spans * nodes_per_span;
    
    u_nodes = zeros(1, total_nodes);  % Preallocate
    idx = 1;  % Index tracker
    
    
    if nodes_per_span > 1

        % Compute Chebyshev nodes in [-1,1]
        % The order is flipped so that resorting is not needed
        x_cheb =  cos(pi * (-2*((1-nodes_per_span):0)' + 1) / (2*(nodes_per_span)));
    else
        x_cheb = 0;  % Single node at midpoint
    end
    
    % Loop over spans and distribute nodes
    for i = 1:num_spans
        u1 = knots(i+degree);
        u2 = knots(i+degree+1);
        
        % Map Chebyshev nodes to [u1, u2]
        u_span = ((u2 - u1)/2) * x_cheb + (u1 + u2)/2;
        
        % Assign to preallocated array
        u_nodes(idx:idx+nodes_per_span-1) = u_span;
        idx = idx + nodes_per_span;
    end

    % Ensure first and last nodes match the first and last knots
    u_nodes(1) = knots(1);
    u_nodes(end) = knots(end);

    % Remove any non-unique values 
    u_nodes = unique(u_nodes, "sorted");
end
