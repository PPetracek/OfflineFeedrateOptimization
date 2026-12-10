function  [Matrix] = SplineValueMatrixSparse(degree, basisDers, spans, numCtrlPnts)
%SPLINEVALUEMATRIXSPARSE - Assemble sparse matrix W such that 
% W*ctrlPnts = evaluations of spline at defined points 
%% PURPOSE:
% Suppose that a knot vector of a spline is given and constant. 
% Given a number of control points of a spline q, evaluations of
% spline basis function at some sequence a_1, ... a_n of points in the knot
% vector interval and information about the spans of the points of the
% sequence {a_i}, construct a matrix W such that W*x = y 
% where x is the vector of control points
% of q and y = q({a_i}) is the vector of values of q 
% at the evaluation points {a_i} 
%% INPUT:  
% degree        - degree of NURBS curve 
% basisDers     - derivatives of velocity profile curve basis functions 
%                 such that basisDers(:,1,:) are basis function values
% spans         - knot span indices of selected points (indexed from 0!) 
%                 on velocity profile curve
% numCtrlPnts   - total number of control points of NURBS curve
%% OUTPUT: 
% Matrix        - Sparse Matrix representing W

%% IMPLEMENTATION:

    % Number of matrix columns is equal to number of control points of q
    nCols = numCtrlPnts;
    % span in knot vector
    nRows = numel(spans);
    % Create sparse matrix object that will be filled in
    % Reserve only the stritly required memory size 
    % (at each point of a knot vector of degree p, at most p + 1 
    % basis functions (or basis function derivatives) can be non-zero)
    rowIndices      = zeros((degree+1)*nRows,1);
    columnIndices   = zeros((degree+1)*nRows,1);
    vals            = zeros((degree+1)*nRows,1);
    num=0;
    % Iterate over knot vector spans
    for i = 1:numel(spans)                   %Evaluating at u_i
         spanIndex = spans(i)+1;
         % Iterate over the non-null basis functions
         for k = 1:(degree+1)              
             num = num+1;
             rowIndices(num,1)      = i;
             columnIndices(num,1)   = (spanIndex-(degree+1))+k;
             vals(num,1)            = basisDers(i,1,k);
         end
    end
    Matrix=sparse(...
        rowIndices(1:num,1),...
        columnIndices(1:num,1),...
        vals(1:num,1),...
        nRows,nCols);
end

