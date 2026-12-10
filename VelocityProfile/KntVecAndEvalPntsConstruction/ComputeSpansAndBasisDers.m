function [Spans,BasisDers] = ComputeSpansAndBasisDers(NumCtrlPnts, Degree, KnotVector, EvalPnts)
%COMPUTESPANSANDBASISDERS Given spline curve knot vector, degree, number of
%control points and vector of evaluation points 
% (in the interior of the knot vector), compute for each evalution point
% the index of its span within the knot vector, and spline basis values, 
% and first and second derivatives at the evaluation point 
%% IMPLEMENTATION:
    
    %Spans
    Spans = zeros(1, numel(EvalPnts));
    for i = 1: numel(Spans)
        Spans(1,i) = findspan(NumCtrlPnts-1, Degree, EvalPnts(i), KnotVector);   
    end

    % Basis ders
    BasisDers = basisfunder(Spans, Degree, EvalPnts, KnotVector, 2);
end

