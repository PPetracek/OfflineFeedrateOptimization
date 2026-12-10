function Svalues = EvaluateFeedCorrInverse2(Uvalues, Coefs, Indices, Lvalues, UvaluesAtLvalues)
%EvaluateFeedCorrInverse2 - find piece-pol inverse via MATLAB built-in func
%% PURPOSE:
% Given a number of parameter values of a NURBS curve, this function
% calculates the approximate arc-lengths at these values via inversion
% of the piecewise polyline function approximating the true
% parameter-to-arc-length functions. This function uses MATLAB built-in
% function for root evaluation
% -------------------------------------------------------------------------
%% INPUT:
% Uvalues           - the 1*numPoints vector of parameter values at which
%                     we want to evaluate the approximate arc-length  
% Coefs             - a 8*numPols array, i-th colum hold coefficients of
%                     the i-th normalized polynomial function ordered by 
%                     descending degree  
% Indices           - 1*(numPols+1) vector of indices of the Uvalues, 
%                     the i-th polynomial function is fitted to data 
%                     Lvalues(Indices(i)) through Lvalues(Indices(i+1)
% Lvalues           - 1*numPoints vector of arc-length estimations at
%                     points of UvaluesAtLvalues
% UValuesAtLvalues  - 1*numPoints vector of parameter values corresponding
%                     to Lvalues (obtained by numerical quadrature methods)  
% -------------------------------------------------------------------------
%% OUTPUT:
% Svalues           - a 1*numPoints vector of arc-length values
%                     corresponding to Uvalues. These points are obtained
%                     by an inversion of the piecewise polynomial function  
%                     approximating the true parameter-to-arc-length 
%                     function  
% -------------------------------------------------------------------------
%% SOURCE:
% Standard knowledge
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    Svalues = zeros(1,numel(Uvalues));
    for i = 1:numel(Uvalues)

        SIndex = GetSpanIndex(Uvalues(i),UvaluesAtLvalues);
        indexInIndices  = GetSpanIndex(SIndex, Indices);

        %Find normalized values of the solution s with Newton Rhapson
        pol = transpose(Coefs(:,indexInIndices));
        solS = NewtonRhapsonPol2(pol, Uvalues(i), 0, 1);
        if(numel(solS)>1)

            
            solS = min(solS);
            msgID = 'FeedrateCorrectionPolynomial:uniqueness';
            msg = 'Feedrate function is not strictly increasing';
            warning(msg);
            % baseException2 = MException(msgID,msg);
            % throw(baseException2)
        end    

        %Denormalize the value
        Svalues(i) = (Lvalues(Indices(indexInIndices+1))-Lvalues(Indices(indexInIndices)))*solS + Lvalues(Indices(indexInIndices));

    end
end