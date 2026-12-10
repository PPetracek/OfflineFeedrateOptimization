function sVals = SplineArclengthUpToOptimized(uVals, nurbsCurve, degree, knots, spanLengths, glNodes, glWeights)
% Vectorized version of SplineArcLengthUpTo
%% INPUTS:
% uVals: parameter values for which arclengths are to be computed
% nurbsCurve: a NRBMAK nurbs curve
% degree: degree of the nurbs curve
% knots: knot vector
% spanLengths: Precomputed integrals of individual knot spans
% glNodes: Nodes of Gauss-Legendre quadrature over [-1,1]
% glWeights: Weights of Gauss-Legendre quadrature over [-1,1]

    % Sanity check to avoid numerical issues
    uVals = max(0, min(uVals, 1));
    numVals = numel(uVals);
    sVals = zeros(size(uVals));
    
    % Number of spans
    numSpans = length(knots) - (degree + 1);
    
    % Get valid knot span start points (ignore leading/trailing degrees)
    spanStart = knots(degree+1:end-degree);
    spanEnd = knots(degree+2:end-degree+1);

    % **Vectorized search for knot spans** using discretization
    spanIndices = discretize(uVals, spanStart);  % Returns the span index for each uVal
    
    % Correct out-of-bound indices (uVals at exact 1 may fall out)
    spanIndices(isnan(spanIndices)) = numSpans;
    
    % Compute the arc length for each uVal
    for i = 1:numVals
        span = spanIndices(i);

        u0 = spanStart(span);
        u1 = spanEnd(span);
        u = uVals(i);
        
        if u == u1  % Exact endpoint case
            sVals(i) = spanLengths(span);
            continue;
        end
        
        % Determine actual integration limits
        a = u0;
        b = min(u1, u);

        % Map GL nodes from [-1,1] to [a,b]
        uEval = ((b - a) / 2) * glNodes + (a + b) / 2;

        % Compute derivatives
        [~, ders] = nurbsCurve.DeriveCurve(numel(uEval), transpose(uEval), 1);

        % Evaluate the integrand
        integrand = transpose(vecnorm(squeeze(ders(:,2,:))));

        % Apply quadrature
        integral = ((b - a) / 2) * sum(glWeights .* integrand);
        
        % Compute cumulative integral
        if span > 1
            sVals(i) = spanLengths(span-1);
        end
        sVals(i) = sVals(i) + integral;
    end

    sVals = reshape(sVals, [], 1);
end

