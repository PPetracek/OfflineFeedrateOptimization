function [Coefficients, Indices] = FitFCPolynomialAdaptiveAux_C(nurbs_curve, Uvalues, Lvalues, mean_square_error, Coefficients, Indices, startIndex)
%FitFCPolynomialAdaptiveAux_C - aux func for FitFCPolynomialAdaptive_C
%% PURPOSE:
% This function fits a polynomial on the data in Uvalues and Lvalues
% if the mean square error of the fit exceeds the given threshold, or the 
% Uvalues do not have enough points to be subdivided further, it stores the
% coefficients. Otherwise, it splits the Uvalues and Lvalues in two halves  
% and calls itself recusively on both.
% -------------------------------------------------------------------------
%% INPUTS:        
% nurbs_curve       - a ON_NurbsWrapper C object representing the NURBS
%                     curve
% Uvalues           - 1*numPoints vector of nurbs curve parameter values
%                     the division (or its subinterval) arrived at through 
%                     an adaptive quadrature method 
% Lvalues           - a 1*numPoints vector of nurbs curve arc-length values
%                   - the division (or its subinterval) arrived at through
%                     an adaptive quadrature method
% mean_square_error - threshold on the MSE of polynomial fit
% Coefficients      - coefficients of the polynomial segments fitted so far 
% Indices           - indices of Uvalues, the i-th polynomial function 
%                     is fitted to data Lvalues(Indices(i)) through 
%                     Lvalues(Indices(i+1))
% startIndex        - index in Lvalues, we aim to fit the polynomial to the
%                     subinterval [Lvalues(startIndices),Lvalues(end)]  
% -------------------------------------------------------------------------
%% OUTPUTS:   
% Coefficients      - a 8*numPols array, i-th colum hold coefficients 
%                     of the i-th normalized polynomial function ordered 
%                     by descending degree  
%
% Indices           - 1*(numPols+1) vector of indices of the Svalues, 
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
    [Coefs,Values]  = FitFCPolynomial_C(nurbs_curve, Uvalues, Lvalues);
    square_error    = ComputeMeanSquareError_C(Uvalues,Values);
    %Both subintervals created by the division need to have size at least 7 
    %(order of the polynomial)
    if(square_error < mean_square_error || numel(Uvalues) < 13) 
        Coefficients = [Coefficients transpose(Coefs)];
        Indices      = [Indices (startIndex + numel(Uvalues)-1)];
        return;
    else
        subintervalSizeLeft = ceil(numel(Uvalues)/2);
        startIndexLeft  = startIndex;
        startIndexRight = startIndex + subintervalSizeLeft -1;
        
        UvaluesLeft  = Uvalues(1 : subintervalSizeLeft);
        LvaluesLeft  = Lvalues(1 : subintervalSizeLeft);
        UvaluesRight = Uvalues(subintervalSizeLeft : numel(Uvalues));
        LvaluesRight = Lvalues(subintervalSizeLeft : numel(Lvalues));
        
        [Coefficients,Indices] = FitFCPolynomialAdaptiveAux_C(nurbs_curve, UvaluesLeft,  LvaluesLeft,  mean_square_error, Coefficients, Indices, startIndexLeft);
        [Coefficients,Indices] = FitFCPolynomialAdaptiveAux_C(nurbs_curve, UvaluesRight, LvaluesRight, mean_square_error, Coefficients, Indices, startIndexRight);  
    end
end
