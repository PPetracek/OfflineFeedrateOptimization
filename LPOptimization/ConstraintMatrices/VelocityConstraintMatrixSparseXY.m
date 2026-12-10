function  [Matrix] = VelocityConstraintMatrixSparseXY(degree, basisDers, spans, numCtrlPnts, nurbsDersWRS)
%VelocityConstraintMatrixSparse - Assemble velocity part of sparse matrix A in LP
%% PURPOSE:
% Given the optimization problem max cq s. t. Mq <= b and q>=0, assemble
% part of matrix M representing velocity, which will be now denoted V
%% INPUT:  
% degree        - degree of NURBS curve representing trajectory 
% basisDers     - derivatives of velocity profile curve basis functions up to the second order at selected points (s_i)
% spans         - knot span indices of selected points (indexed from 0!) on velocity profile curve
% numCtrlPnts   - total number of control points of curve representing velocity profile
% nurbsDersWRS  - derivatives of NURBS curve representing trajectory with respect to S at point u_i corresponding to lenghts s_i
%% OUTPUT: 
% Matrix        - LPSparseMatrix class object representing V

%% IMPLEMENTATION:
% Number of matrix columns is equal to number of control points of q
nCols = numCtrlPnts;
% 2 rows for axis x, y velocities and 1 for toolpath velocity for each
% span in knot vector
nRows = 3*numel(spans);
% Create sparse matrix object that will be filled in
rowIndices      = zeros(nCols*nRows,1);
columnIndices   = zeros(nCols*nRows,1);
vals            = zeros(nCols*nRows,1);
num=0;
% Iterate over knot vector spans
    for i = 1:numel(spans)                   %Evaluating at u_i
         spanIndex = spans(i)+1;
         % Iterate over X, Y
         for j = 1:2    
             % Iterate over non-zero basis functions
             for k = 1:(degree+1)              
                 num = num+1;
                 rowIndices(num,1)      = 3*(i-1)+j;
                 columnIndices(num,1)   = (spanIndex-(degree+1))+k;
                 vals(num,1)            = ((nurbsDersWRS(j,2,i))^(2)) * basisDers(i,1,k);
             end
         end
         % Toolpath 
         % Iterate over the non-null basis functions
         for k = 1:(degree+1)              
             num = num+1;
             rowIndices(num,1)      = 3*(i-1)+3;
             columnIndices(num,1)   = (spanIndex-(degree+1))+k;
             vals(num,1)            = basisDers(i,1,k);
         end
    end
    % Storing in a sparse matrix object
    Matrix=sparse(rowIndices(1:num,1),columnIndices(1:num,1),vals(1:num,1),nRows,nCols);
end

