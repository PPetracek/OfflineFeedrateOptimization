function  [Matrix] = VelocityConstraintMatrixConveyorSparseXY(degree, basisDers, spans, numCtrlPnts, nurbsDersWRS)
%VelocityConstraintMatrixConveyorSparseXY - Assemble velocity 
% part of sparse matrix V in LP in the XY setting 
% where the conveyor moves in the X-axis
%% PURPOSE:
% Given the optimization problem max cq s. t. Mq <= b and q>=0, assemble
% part of matrix M representing velocity, which will be now denoted V
%% INPUT:  
% degree        - degree of NURBS curve representing trajectory 
% basisDers     - derivatives of q basis functions up 
%                 to the second order at selected points (s_i)
% spans         - knot span indices of selected points (INDEXED FROM 0!) 
% numCtrlPnts   - total number of control points 
% nurbsDersWRS  - derivatives of NURBS curve representing trajectory 
%                 with respect to arclength (S) at 
%                 point u_i corresponding to lenghts s_i
%% OUTPUT: 
% Matrix        - LPSparseMatrix class object representing V
%% IMPLEMENTATION:

    % Number of matrix columns is equal to number of control points of q
    nCols = numCtrlPnts;
    % 2 rows for axis x, 1 for axis y velocity 
    % and 1 for toolpath velocity for each
    % span in knot vector
    nRows = 3*numel(spans);
    
    % Preallocate memory for non-zero values and their corresponding row
    % and value indices
    num = 0;
    rowIndices      = zeros((degree+1)*nRows,1);
    columnIndices   = zeros((degree+1)*nRows,1);
    vals            = zeros((degree+1)*nRows,1);

    % Iterate over collocation points
    for i_point = 1:numel(spans)                   %Evaluating at u_i
         spanIndex = spans(i_point)+1;
         % Iterate over X, Y
         for j_axis = 1:2
             if j_axis == 1 % X axis
                 for k_basis = 1:(degree+1)

                     num = num+1;
                     rowIndices(num,1) = 3*(i_point-1) + j_axis;
                     columnIndices(num,1) = (spanIndex-(degree+1)) + k_basis;
                     vals(num,1) = basisDers(i_point,1,k_basis); 
                 end
             else % Y axis
                 % Iterate over non-zero basis functions
                 for k_basis = 1:(degree+1)              
                     num = num+1;
                     rowIndices(num,1)      = 3*(i_point-1) + j_axis;
                     columnIndices(num,1)   = (spanIndex-(degree+1)) + k_basis;
                     vals(num,1)            = ...
                         ((nurbsDersWRS(j_axis,2,i_point))^(2)) *...
                         basisDers(i_point,1,k_basis);
                 end
             end
         end % ! Iterating over the X,Y axes

         % Toolpath feedrate limit
         % Iterate over the non-null basis functions
         for k_basis = 1:(degree+1)              
             num = num+1;
             rowIndices(num,1)      = 3*(i_point-1) + 3;
             columnIndices(num,1)   = (spanIndex-(degree+1)) + k_basis;
             vals(num,1)            = basisDers(i_point,1,k_basis);
         end
    end % ! Iteration over collocation points
    
    % Create the sparse matrix
    Matrix=sparse(...
        rowIndices(1:num,1),...
        columnIndices(1:num,1),...
        vals(1:num,1),...
        nRows,nCols);
end

