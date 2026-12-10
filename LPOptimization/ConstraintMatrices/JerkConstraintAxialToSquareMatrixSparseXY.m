function [Matrix] = JerkConstraintAxialToSquareMatrixSparseXY(degree, basisDers, spans, numCtrlPnts, nurbsDersWRS)
%JerkConstraintAxialToSquareMatrixSparse - Assemble sparse matrix desribing
% the linear part of the jerk constraint (the part that gets multiplied 
% by the square root of q)
% The output of this function is meant to be used in the NL solution of the
% jerk limited feedrate optimization with jerk constraint squared. Thus,
% in this formulation there is only one row per evaluation point and axis 
% (no need to encode absolute value by two constraints) 
%% INPUT:  
% degree        - degree of NURBS curve q 
% basisDers     - derivatives of basis functions of q up to the 
%                 second order at evaluation points (s_i)
% spans         - knot span indices of evaluation points (INDEXED FROM 0!) 
% numCtrlPnts   - total number of control points of q
% nurbsDersWRS  - derivatives of q with respect to to arclength (S) 
%                 at natural parameter points point u_i 
%                 corresponding to lenghts s_i
%% OUTPUT: 
% Matrix        - sparse class representing the linear part of the jerk
%                 constraint
%% IMPLEMENTATION:

    num   = 0;
    nCols = numCtrlPnts;
    nRows = 2*numel(spans);
    rowIndices      = zeros((degree+1)*nRows,1);
    columnIndices   = zeros((degree+1)*nRows,1);
    vals            = zeros((degree+1)*nRows,1);
    
    for i = 1:numel(spans)                 %Evaluating at u_i
        spanIndex = spans(i)+1;
        for j =1:2                         %Iterate over space dimensions            
            for k=1: (degree+1)            %Iterate over the non-null basis functions

                num = num+1;
                rowIndices(num,1)      = 2*(i-1)+j;
                columnIndices(num,1)   = (spanIndex-(degree+1))+k;
                vals(num,1)            = ...
                    ((nurbsDersWRS(j,4,i))*basisDers(i,1,k) + ...
                    (1.5)*nurbsDersWRS(j,3,i)*basisDers(i,2,k) + ...
                    (0.5)*nurbsDersWRS(j,2,i)*basisDers(i,3,k));
            end
        end
    end
    % Reshape output values
    rowIndices      = rowIndices(1:num,1);
    columnIndices   = columnIndices(1:num,1);
    vals            = vals(1:num,1);
    % Storing in a sparse matrix
    Matrix = sparse(rowIndices,columnIndices,vals,nRows,nCols);
end

