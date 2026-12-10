function [CoefVec] = VelocitySqrtQCoefficientVector(spans, nurbsDersWRS, alpha_v)
%VELOCITYQCOEFFICIENTVECTOR Summary of this function goes here
%   Detailed explanation goes here

    nCols = 1;
    nRows = 2*numel(spans);
    CoefVec = zeros(nRows, nCols);

    for i = 1:numel(spans)                                  %Evaluating at u_i
        for j =1:2                                          %Iterate over space R2 dimensions            

            rowIndex                = 2*(i-1)+j;
            CoefVec(rowIndex,1)     = alpha_v(j)*nurbsDersWRS(j,2,i);
        end
    end
end

