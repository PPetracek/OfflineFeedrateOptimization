function [nodes] = GetKnotVectorChebyshevPointsPerSpan(degree, N, knotVector)
% GetKnotVectorChebyshevPointsPerSpan - compute N Chebyshev node within 
% each nontrivial knot span of a given knot vector
%% INPUT:
%   degree          - curve degree (most typically 3)
%   N               - number of Chebyshev nodes to construct in each 
%                     non-trivial knot span
%   knotVector      - clamped knot vector
%% OUTPUT
%   nodes           - SORTED (sic!) array of unique Chebyshev nodes 
%                     computed on the whole vector
%% IMPLEMENTATION:
    
    assert(isscalar(N) && isfinite(N) && N >= 1 && N == floor(N), ...
       "The number of Chebyshev nodes must be an integer >= 1!");
    % N Chebyshev nodes on the interval [-1,1]
    cheb = cos(pi * (-2*((1-N):0) + 1) / (2*(N)));
    
    % Preallocate using the total number of spans in the clamped knot sequence.
    % If internal knots are repeated, some spans have zero length and will be
    % skipped, so this is only an upper bound on the required storage.
    nspans = numel(knotVector)-2*degree-1;
    nodes = zeros(1, nspans*N);
    
    j = 1; % Index of nonzero spans encountered so far
    for i = 1:nspans
        
        % Endpoints of the i-th knot span
        a = knotVector(1, i+degree);
        b = knotVector(1, i+degree+1);

        if(a~=b)
            % Rescale 
            nds = ((b-a)/2)*cheb+(a+b)/2;
            nodes((j-1)*N+1:(j)*N) = nds;
            j = j+1;
        end
    end

    % Remove excess dimensions
    nodes = nodes(1:(j-1)*N);
    % Sort as ascending
    nodes = sort(unique(nodes),'ascend');
end

