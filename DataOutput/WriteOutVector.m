function WriteOutVector(vec, fileName)
assert(size(vec,1)==1, 'Input has to be a 1*k vector');

fileId = fopen(fileName,'wt');
fprintf(fileId, '%d \r\n', numel(vec));
fprintf(fileId, '%15.15f\r\n', vec);
fileID = fclose(fileId);
end