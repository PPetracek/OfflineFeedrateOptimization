function square_error = ComputeMeanSquareError_C(TrueValues, EstimatedValues)
%ComputeMeanSquareError_C  - computes MSE of 1-dim data
%% PURPOSE:
% Given a vectro of true data and measured data (1 dimensional) compute the
% mean square error between those sets
% -------------------------------------------------------------------------
%% INPUT:
% TrueValues        - a 1*numPoints array of true values 
% EstimatedValues   - a 1*numPoints array of estimated values
% -------------------------------------------------------------------------
%% OUTPUT:
% square_error      - MSE error between TrueValues and EstimatedValues
% -------------------------------------------------------------------------
%% SOURCE:
% Standard knowledge
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    square_error = (1/(numel(TrueValues)))*sum((TrueValues-EstimatedValues).^2);    
end