function [nodes] = GetKnotVectorUniformPointsInsideSpan(degree, N, knotVector)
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
   "The number of internal nodes per span must be an integer >= 1!");

% Preallocate using the total number of spans in the clamped knot sequence.
% If internal knots are repeated, some spans have zero length and will be
% skipped, so this is only an upper bound on the required storage.
nspans = numel(knotVector)-2*degree-1;
nodes = zeros(1, nspans*N);

uniform = -1 + 2/(N+1)*(1:N);

j = 1; % Index of nonzero spans encountered so far
for i = 1:nspans
    
    % Endpoints of the i-th knot span
    a = knotVector(1, i+degree);
    b = knotVector(1, i+degree+1);

    if(a~=b)
        % Rescale 
        nds = ((b-a)/2)*uniform+(a+b)/2;
        nodes((j-1)*N+1:(j)*N) = nds;
        j = j+1;
    end
end

% Remove excess dimensions
nodes = nodes(1:(j-1)*N);
% Sort as ascending
nodes = sort(unique(nodes),'ascend');

end

