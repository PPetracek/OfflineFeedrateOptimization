function WriteOut3DDataInLine(Points, fileName)
dim = size(Points,1);
length = size(Points,2);
assert(dim == 3, "The array of points needs to be 3 x numPoints");

fileId = fopen(fileName,'wt');
fprintf(fileId, '%d\r\n', length);
for i = 1:length
fprintf(fileId, '%15.15f \r\n', Points(1,i));
fprintf(fileId, '%15.15f \r\n', Points(2,i));
fprintf(fileId, '%15.15f \r\n', Points(3,i));
end
fileID = fclose(fileId);
end