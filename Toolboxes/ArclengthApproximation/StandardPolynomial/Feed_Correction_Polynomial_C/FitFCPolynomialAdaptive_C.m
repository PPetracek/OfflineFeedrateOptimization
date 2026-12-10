function [Coefficients, Indices] = FitFCPolynomialAdaptive_C(nurbs_curve, Uvalues, Lvalues, mean_square_error)
%FitFCPolynomialAdaptive_C - fit piece-pol func to arc-length vals
%% PURPOSE:
% Adaptively fit a piecewise polynomial function to the arc-length values
% obtained from numerical quadrature
% -------------------------------------------------------------------------
%% INPUTS:
% nurbs_curve       - a ON_WRAPPER object representing the nurbs curve
% Uvalues           - 1*numPoints vector of nurbs curve parameter values
%                     the division arrived at through an adaptive 
%                     quadrature method   
% Lvalues           - 1*numPoints vector of arc-length estimations a points
%                     of Uvalues
% mean_square_error - scalar value
%                   - upper bound of the maximal deviation of each 
%                     polynomial segment from the estimated data.   
% -------------------------------------------------------------------------
%% OUTPUTS:
% Coefficients      - a 8*numPols array, i-th colum hold coefficients of
%                     the i-th normalized polynomial function ordered by 
%                     descending degree  
%
% Indices           - 1*(numPols+1) vector of indices of the Uvalues, 
%                     the i-th polynomial function is fitted to data 
%                     Lvalues(Indices(i)) through Lvalues(Indices(i+1))  
% -------------------------------------------------------------------------
%% SOURCE:
% This method follows the one described in: 
% [Heng, M., Erkormaz, K.] Design of a NURBS interpolator with minimal
% feed fluctuation and continuous feed rate capability. INTERNATIONAL
% JOURNAL OF MACHINE TOOLS & MANUFACTURE 2010 Vol. 50 Issue 3, 
% Pages 281--293, DOI: 10.1016/j.ijmachtools.2009.11.005
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    Coefficients = zeros(8,0);
    Indices = zeros(1,0);
    startIndex = 1;
    Indices = [1, Indices];
    [Coefficients, Indices] = FitFCPolynomialAdaptiveAux_C(nurbs_curve, Uvalues, Lvalues, mean_square_error, Coefficients, Indices, startIndex);
end

