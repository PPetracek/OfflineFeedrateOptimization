function val = NewtonRhapsonPol(polCoefs, targetVal, precision, startValue)
%NewtonRhapsonPol - eval inverse of a polynomial using Newton's method
%% PURPOSE: 
% Given the coefficients of a polynomial and a target value, find
% the polynomial parameter value such that the evaluation of the polynomial
% at this value equals the target value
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
    polDerCfs = polyder(polCfs);

    val = startValue;
    iter_limit = 100;
    it_count = 0;
    while(abs(val)>precision && it_count < iter_limit)
        val = val - polyval(polCfs,val)/polyval(polDerCfs,val); 
        it_count = it_count+1;
    end
end