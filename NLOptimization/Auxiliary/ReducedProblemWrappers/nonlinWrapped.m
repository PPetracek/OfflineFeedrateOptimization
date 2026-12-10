function [c, ceq, gradcFree, gradceqFree] = nonlinWrapped(yFree, assembleY, idxFree, nonlin_full)
%NONLINWRAPPED Summary of this function goes here
%   Detailed explanation goes here

    yFull = assembleY(yFree);
    if nargout > 2
        [c, ceq, gradcFull, gradceqFull] = nonlin_full(yFull);

        % Keep only rows corresponding to free variables
        gradcFree = gradcFull(idxFree, :);

        if isempty(gradceqFull)
            gradceqFree = [];
        else
            gradceqFree = gradceqFull(idxFree, :);
        end
    else
        [c, ceq] = nonlin_full(yFull);
    end
end

