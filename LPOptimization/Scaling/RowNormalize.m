function [M_scaled,b_scaled] = RowNormalize(M,b)
%ROWNORMALIZE Row normalize a linear system (matrix and right hand side)
%   Detailed explanation goes here


%% IMPLEMENTATION:

    M_row_norms = max(abs(M), [], 2);
    M_row_norms(M_row_norms<=1e-14) = 1;

    b_row_norms = abs(b);
    b_row_norms(b_row_norms <= 1e-14) = 1;

    row_scales = max([M_row_norms, b_row_norms],[], 2);
    
    M_scaled = M./row_scales;
    b_scaled = b./row_scales;
end

