function WriteOutNurbsInfo(nurbs_nrbmak, filename)

fileId = fopen(filename,'wt');
fprintf(fileId, '%d\r\n', nurbs_nrbmak.order-1);
fprintf(fileId, '%d\r\n', numel(nurbs_nrbmak.knots));
fprintf(fileId, '%d\r\n', nurbs_nrbmak.number);
dim = nurbs_nrbmak.dim;

%Write out knot vector
for i = 1:numel(nurbs_nrbmak.knots)
    fprintf(fileId, '%15.15f \r\n', nurbs_nrbmak.knots(i));
end
%Write out control points
for i = 1:nurbs_nrbmak.number
for j = 1:dim
    val = nurbs_nrbmak.coefs(j,i);
    fprintf(fileId, '%15.15f \r\n', val);
end
if (dim<4)
    if(dim<3)
        for k = dim+1:3
            fprintf(fileId, '%15.15f \r\n', 0.0);
        end
    end
    fprintf(fileId, '%15.15f \r\n', 1.0);
end
end
fclose(fileId);
end