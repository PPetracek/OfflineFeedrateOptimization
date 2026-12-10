function [nodes] = GetKnotVectorChebyshevNodes(degree, N, knotVector)
% GetKnotVectorChebyshevNodes - compute N Chebyshev node within each basis
% function support interval of a given knot vector
%% INPUT:
%   degree          - curve degree (most typically 3)
%   N               - number of Chebyshev nodes to construct in each basis
%                     function support
%   knotVector      - clamped knot vector
%% OUTPUT
%   nodes           - SORTED (sic!) array of unique Chebyshev nodes 
%                     computed on the whole vector
%% IMPLEMENTATION:

    numCtrlPnts = numel(knotVector)-(degree+1);
    
    assert(N>=1, "The number of Chebyshev nodes must be an integer >= 1!");
    % N Chebyshev nodes on the interval [-1,1]
    cheb = cos(pi * (-2*((1-N):0) + 1) / (2*(N)));
    
    nodes = zeros(1, numCtrlPnts*N);
    
    j = 1; % Index of nonzero supports encountered so far
    for i = 1:numCtrlPnts
        
        % Endpoints of the i-th basis function support
        
        a = knotVector(1, i);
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