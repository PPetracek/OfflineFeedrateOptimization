function WriteOut3DData(Points, fileName, Mode)
dim = size(Points,1);
length = size(Points,2);
assert(dim == 3, "The array of points needs to be 3 x numPoints");
fileId = fopen(fileName,Mode);

%fprintf(fileId, '%d', length);
for i = 1:length
fprintf(fileId, '%15.9f ',     Points(1,i));
fprintf(fileId, '%15.9f ',     Points(2,i));
fprintf(fileId, '%15.9f\r\n', Points(3,i));
end
fileId = fclose(fileId);
end