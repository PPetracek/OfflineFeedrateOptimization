function [Matrix] = JerkConstraintAxialMatrixSparseXY(degree, basisDers, spans, numCtrlPnts, nurbsDersWRS)
%JerkConstraintAxialMatrixSparseXY - Assemble jerk part of 
% the LP formulation in the XY plane.
%% PURPOSE:
% Given the optimization problem max cq s. t. Mq <= b and q>=0, assemble
% part of matrix M representing jerk
%% INPUT:  
% degree        - degree of NURBS curve representing trajectory 
% basisDers     - derivatives of velocity profile curve basis functions 
%                 up to the second order at selected points (s_i)
% spans         - knot span indices of selected points (indexed from 0!) 
% numCtrlPnts   - total number of control points of spline curve
% nurbsDersWRS  - derivatives of spline curve with respect to arclength (S)
%                 at point u_i corresponding to lenghts s_i
%% OUTPUT: 
% Matrix        - sparse matrix representing the linear part of the jerk
%                 equality
%% IMPLEMENTATION:
    % Assemble the positive part of matrix J
    num   = 0;
    nCols = numCtrlPnts;
    nRows = 2*numel(spans);
    rowIndices      = zeros((degree+1)*nRows,1);
    columnIndices   = zeros((degree+1)*nRows,1);
    vals            = zeros((degree+1)*nRows,1);
    
    for i = 1:numel(spans)                 %Evaluating at u_i
        spanIndex = spans(i)+1;
        for j =1:2                         %Iterate over space R3 dimensions            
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
    
    % Vertical concatenation of positive and negative parts encoding 
    % the absolute value constraints matrices
    Matrix = sparse(...
        [rowIndices; rowIndices+nRows],...
        [columnIndices; columnIndices],...
        [vals; vals.*(-1)],...
        2*nRows,nCols);
end