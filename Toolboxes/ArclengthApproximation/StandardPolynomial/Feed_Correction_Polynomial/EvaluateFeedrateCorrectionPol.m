function values = EvaluateFeedrateCorrectionPol(Svalues, Coefs, Indices, Lvalues)
%EvaluateFeedrateCorrectionPol - evaluate piecewise-pol function
%% PURPOSE:
% Given a vector of length values from the interval [0,L_tot], 
% return the respective values of the original parameter by evaluating 
% the piecewise polynomial approximation of the arc-length function
% -------------------------------------------------------------------------
%% INPUTS:
% Svalues           - a 1*numEvalPnts array of length values at which we 
%                     want to calculate the respective parameter values  
% Coefs             - a 8*numPols array of coefficients of the normalized
%                     polynomial functions approximating the arc-length 
%                     function
% Indices           - 1*(numPols+1) vector of indices of the Svalues, 
%                     the i-th polynomial function is fitted to data 
%                     Lvalues(Indices(i)) through Lvalues(Indices(i+1))
% Lvalues           - 1*numQuadPoints vector of approximate arclengths of 
%                     a nurbs_curve evaluated by an adaptive numerical 
%                     quadrature  
% -------------------------------------------------------------------------
%% OUTPUTS:
% values            - a 1*numEvalPnts vector of parameter values
%                     corresponding to Svalues
% -------------------------------------------------------------------------
%% SOURCE:
% Original
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    if(isrow(Svalues))
        numelements = numel(Svalues);
        values = zeros(1 , numelements);
        for i=1:numelements   
            indexInLvalues = GetSpanIndex(Svalues(i), Lvalues);
            indexInIndices = GetSpanIndex(indexInLvalues,Indices);
            pol = transpose(Coefs(:,indexInIndices));
            %Evaluate pol at the normalized value
            %The max(0,val) is there because the polynomial might produce some very
            %small (in abs value) negative values near zero
            normalizedValue = (Svalues(i)-Lvalues(Indices(indexInIndices))) / (Lvalues(Indices(indexInIndices+1))-Lvalues(Indices(indexInIndices)));
            values(1,i) = max(0,polyval(pol, normalizedValue));
        end
    else
        error('EvaluateFeedrateCorrectionPol: value parameter is not a row vector');
    end
end    