function polroots = NewtonRhapsonPol2(polCoefs, targetVal, lowerBound, upperBound)
%NewtonRhapsonPol2 - find pol inverse at point using MATLAB built-in func
%% PURPOSE: 
% Given the coefficients of a polynomial and a target value, find
% the polynomial parameter value such that the evaluation of the polynomial
% at this value equals the target value. This function uses MATLAB 
% built-in root-finding method 
% -------------------------------------------------------------------------
%% INPUT: 
% polCoefs    - one dimensional array of the polynomial coefficients
% targetVal   - target value whose inverse under the given polynomial we
%               seek
% precision   - scalar value that specifies the precision of
%               approximation
% startValue  - starting value of the algorithm
% -------------------------------------------------------------------------
%% OUTPUT: 
% val         - scalar value that approximates the value of polynomial
%               inverse at targetVal
% -------------------------------------------------------------------------
%% SOURCE:
% Standard knowledge
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    polCfs = polCoefs;
    polCfs(end) = polCfs(end)-targetVal;
    %Using advanced precision root finding method
    polroots = roots(polCfs);

    %Select only real roots that lie in [lowerBound,upperBound]
    polroots = polroots((imag(polroots)==0) & (real(polroots)>=lowerBound) & (real(polroots)<=upperBound+eps(10)));
    if(abs(real(polroots)-upperBound)<=eps(10))
        polroots = upperBound;
    end
end