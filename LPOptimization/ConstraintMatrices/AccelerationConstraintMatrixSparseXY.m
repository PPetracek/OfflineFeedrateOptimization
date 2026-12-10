function [Matrix] = AccelerationConstraintMatrixSparseXY(degree, basisDers, spans, numCtrlPnts, nurbsDersWRS)
%AccelerationConstraintMatrixSparse - 
% Assemble acceleration part LP as a sparse matrix
%% PURPOSE:
% Given the optimization problem max cq s. t. Mq <= b and q>=0, assemble
% part of matrix M representing acceleration, which will be now denoted A
%% INPUT:  
% degree        - degree of NURBS curve representing trajectory  
% basisDers     - derivatives of curve basis functions 
%                 up to the second order at selected points (s_i)
% spans         - knot span indices of selected points (INDEXED FROM 0!)
% numCtrlPnts   - total number of control points of curve 
% nurbsDersWRS  - derivatives of curve representing trajectory with 
%                 respect to arclength (S) at point u_i corresponding 
%                 to lengths s_i
%% OUTPUT: 
% Matrix        - LPSparseMatrix class object representing A
%% IMPLEMENTATION:

    % Assemble matrix A
    num   = 0;
    nCols = numCtrlPnts;
    nRows = 3*numel(spans);
    rowIndices      = zeros((degree+1)*nRows,1);
    columnIndices   = zeros((degree+1)*nRows,1);
    vals            = zeros((degree+1)*nRows,1);

    for i = 1:numel(spans)          %Evaluating at u_i
        spanIndex = spans(i)+1;
        for j =1:2                  %Iterate over space R2 dimensions            
            for k=1: (degree+1)     %Iterate over the non-null basis functions
                num = num+1;
                rowIndices(num,1)      = 3*(i-1)+j;
                columnIndices(num,1)   = (spanIndex-(degree+1))+k;
                vals(num,1)            = ...
                    (nurbsDersWRS(j,3,i))*basisDers(i,1,k) + ...
                    (0.5)*(nurbsDersWRS(j,2,i))*basisDers(i,2,k);
            end
        end
        for k=1: (degree+1)         %Iterate over the non-null basis functions
            num = num+1;
            rowIndices(num,1)      = 3*(i-1)+3;
            columnIndices(num,1)   = (spanIndex-(degree+1))+k;
            vals(num,1)            = (0.5)*basisDers(i,2,k);
        end
    end

    % Reshape output values
    rowIndices      = rowIndices(1:num,1);
    columnIndices   = columnIndices(1:num,1);
    vals            = vals(1:num,1);

    % Vertical concatenation of matrices A and -A encoding the absolute
    % value of the constraints
    Matrix=sparse(...
        [rowIndices; rowIndices+nRows],...
        [columnIndices; columnIndices],...
        [vals; vals.*(-1)],...
        2*nRows,nCols);
end