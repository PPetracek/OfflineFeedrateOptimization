function [spanArclengths, glNodes, glWeights] = SplineCumSpanArclengths(nurbsCurve, degree, knots, glDegree)
%SplineCumSpanArclengths - compute the cumulative arclengths of spline knot spans
%using Gauss-Legendre quadrature
%% INPUT:
% nurbsCurve: a NRBMAK nurbs curve
% degree: degree of the nurbs curve
% knots: knot vector
% glDegree: degree of Gauss-Legendre quadrature
% -------------------------------------------------------------------------
%% OUTPUT:
% spanArclengths        - A numSpans*1 array
%                         The i-th value represents the estimated arclength  
%                         at the end point of the i-th span
% glNodes               - Gauss-Legendre nodes of degree glDegree on [-1,1]
% glWeights             - Gauss-Legendre weights of degree glDegree on [-1,1]
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    % Compute Gauss-Legendre nodes and weights
    [glNodes, glWeights] = lgwt(glDegree,-1,1);    

    numSpans = length(knots) - (degree+1);
    spanArclengths = zeros(numSpans,1);

    for span = 1:numSpans
        a = knots(span + degree);
        b = knots(span + degree + 1);

        % Map GL nodes from [-1,1] to [a,b]
        uEval = ((b - a) / 2) * glNodes + (a + b) / 2;
        
        % Compute derivatives
        [~,ders] = nurbsCurve.DeriveCurve(numel(uEval) , transpose(uEval), 1);
  
        % Evaluate the integrand
        integrand = transpose(vecnorm(squeeze(ders(:,2,:))));

        % Apply quadrature
        integral = ((b - a) / 2) * sum(glWeights .* integrand);

        assert(integral>=0, 'Span integral negative!')

        spanArclengths(span) = integral;        
    end

    spanArclengths = cumsum(spanArclengths);
end