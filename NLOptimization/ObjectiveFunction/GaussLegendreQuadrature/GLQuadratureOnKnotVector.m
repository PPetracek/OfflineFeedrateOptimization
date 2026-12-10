function [w, pnts, spans] = GLQuadratureOnKnotVector(knotVec, degree, NLegendre)
%GLQuadratureOnKnotVector - compute Gauss-Legendre nodes for each knot span
%in a knot vector
%% INPUTS:
% knotVec           - 1*M clamped spline knot vector
% degree            - spline curve degree
% NLegendre         - required number of Gauss-Legendre knots in each
%                     knot span
% -------------------------------------------------------------------------
%% OUTPUTS:
% w                 - 1x(NLegendre*Nspans) vector of GL weights
% pnts              - 1x(NLegendre*Nspans) vector of GL nodes
% spans             - 1xNspans vector of ZERO INDEXED (!) span indices 
%                     of GL nodes  
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    nSpans = numel(knotVec)-(2*degree+1);
    [nodes, weights] = gaussquadrule(NLegendre,'Legendre');

    pnts = zeros(1, NLegendre*nSpans);
    
    spans = 1:1:nSpans;
    spans = repelem(spans, 1,NLegendre);
    spans = spans-1+degree; % Conversion to zero indexing to be consistent with the other span definitions

    w = zeros(1, NLegendre*nSpans);

    for iSpan = 1 : nSpans

        a = knotVec(degree+iSpan);
        b = knotVec(degree+iSpan+1);

        pnts((iSpan-1)*NLegendre+1:iSpan*NLegendre) = (b-a)/2*nodes + (a+b)/2;
           w((iSpan-1)*NLegendre+1:iSpan*NLegendre) = weights*(b-a)/2;
    end
end