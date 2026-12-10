function [f_free, grad_f_free] = objWrapped(yFree, assembleY, idxFree, objective_full)
%OBJWRAPPED Given the objective function for a full problem (including fixed variables)
% and parameters specifying which variables are fixed, call the objective
% function and return results corresponding to the free part of the problem
% (with fixed dimensions removed)
%% IMPLEMENTATION:
    yFull = assembleY(yFree);
    if nargout > 1
        [f_free, gFull] = objective_full(yFull);
        grad_f_free = gFull(idxFree);
    else
        f_free = objective_full(yFull);
    end
end

