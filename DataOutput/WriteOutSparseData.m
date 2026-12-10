function WriteOutSparseData(rowIndices, colIndices, vals, nCols, nRows, name)
%% PURPOSE:
% Given the data necessary to initialize and fill a sparse matrix,
% write these data in a .txt file with a specified name
% -------------------------------------------------------------------------
%% INPUT:
% rowIndices        - a 1*numNonZeroElements vector of row indices in 
%                     MATLAB's 1-based indexing (!)
% colIndices        - a 1*numNonZeroElements vector of column indices in 
%                     MATLAB's 1-based indexing (!) 
% -------------------------------------------------------------------------
%% OUTPUT:
% A text file 'name.txt' with the following format
% nCols
% nRows
% nVals
% rowIndices (each element on its own line)
% colIndices (each element on its own line)
% vals       (each element on its own line)   
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
fileId = fopen(name,'wt');
%% Write out matrix dimensions
%Number of columns
fprintf(fileId, '%d \r\n', nCols);
%Number of rows
fprintf(fileId, '%d \r\n', nRows);
%% Write out the number of non-null values of the matrix
numVals = numel(rowIndices);
fprintf(fileId, '%d \r\n', numVals);
%% Write out index values
% row indices
fprintf(fileId, '%15.15f\r\n', rowIndices-1);
% column indices
fprintf(fileId, '%15.15f\r\n', colIndices-1);
%% Write out non-zero values
fprintf(fileId, '%15.15f\r\n', vals);

fileId = fclose(fileId);
end