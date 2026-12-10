function [Matrix] = AccelerationConstraintAxialMatrixSparseXY(degree, basisDers, spans, numCtrlPnts, nurbsDersWRS)
%AccelerationConstraintAxialMatrixSparse - Assemble acceleration part of sparse matrix M in LP
%% PURPOSE:
% Given the optimization problem max cq s. t. Mq <= b and q>=0, assemble
% part of matrix M representing acceleration, which will be now denoted A
% This matrix represents only the axial limits, not the tangential limit
%% INPUT:  
% degree        - degree of NURBS curve representing trajectory  
% basisDers     - derivatives of velocity profile curve basis functions up to the second order at selected points (s_i)
% spans         - knot span indices of selected points (indexed from 0!) on velocity profile curve
% numCtrlPnts   - total number of control points of curve representing velocity profile
% nurbsDersWRS  - derivatives of NURBS curve representing trajectory with respect to S at point u_i corresponding to lenghts s_i
%% OUTPUT: 
% Matrix        - LPSparseMatrix class object representing A

%% IMPLEMENTATION:
    % Assemble matrix A
    nCols = numCtrlPnts;
    nRows = 2*numel(spans);
    rowIndices      = zeros((degree+1)*nCols,1);
    columnIndices   = zeros((degree+1)*nCols,1);
    vals            = zeros((degree+1)*nCols,1);
    % Create sparse matrix object that will be filled in
    num=0;
    for i = 1:numel(spans)            %Evaluating at u_i
        spanIndex = spans(i)+1;
        for j =1:2                    %Iterate over space R2 dimensions            
            for k=1: (degree+1)       %Iterate over the non-null basis functions
                num = num+1;
                rowIndices(num,1)      = 2*(i-1)+j;
                columnIndices(num,1)   = (spanIndex-(degree+1))+k;
                vals(num,1)            = (nurbsDersWRS(j,3,i))*basisDers(i,1,k) + (0.5)*(nurbsDersWRS(j,2,i))*basisDers(i,2,k);
            end
        end
    end
    % Reshape output values
    rowIndices      = rowIndices(1:num,1);
    columnIndices   = columnIndices(1:num,1);
    vals            = vals(1:num,1);
    % Vertical concatenation of matrices A and -A and storing in a sparse
    % matrix object
    Matrix=sparse(...
	[rowIndices; rowIndices+nRows], ...
	[columnIndices; columnIndices], ...
	[vals; vals.*(-1)], ...
	2*nRows,nCols);
end