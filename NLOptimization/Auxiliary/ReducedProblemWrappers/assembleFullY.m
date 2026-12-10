function [yFull] = assembleFullY(yFree, yFix, idxFree)
%ASSEMBLEFULLY Given a vector which does not contain fixed elements, the
%fixed element values and a vector of indices identifying which elements 
% are not fixed, assemble the full vector representation 

    yFull = yFix;
    yFull(idxFree) = yFree;
end

