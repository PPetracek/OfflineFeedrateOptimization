function [CjQ, CjQprime, CjQprimeprime] = TrackingConstraintJerkPartCoefficients(spans, nurbsDersWRS, alpha_j)
%TRACKINGCONSTRAINTJERKPARTCOEFFICIENTS Compute the coefficients of
%individual summands of the jerk part of the tracking constraint
%   The tracking constraint including jerk has the form
%   |alpha_v*v + alpha_a*a + alpha_j*j|<eps_tracking
%   The jerk part is 
%   alpha_j*j = sqrt(q)*[alpha_j*r'''*q + alpha_j*1.5*r''*q' + alpha_j*0.5*r'*q'']
%   This function computes the coefficients
%   CjQ = alpha_j*r'''
%   CjQprime = alpha_j*1.5*r''
%   CjQprimeprime = alpha_j*0.5*r'
%   In other words, the coefficient of terms in the bracket 
%   corresponding to q, q' and q'', respectively
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    nEval = numel(spans);
    nRows = 2*nEval;

    assert(numel(alpha_j) == 2, ...
        "The alpha_j vector must contain exactly two elements.");

    assert(size(nurbsDersWRS,1) >= 2, ...
        "nurbsDersWRS must contain at least two spatial dimensions.");

    assert(size(nurbsDersWRS,2) >= 4, ...
        "nurbsDersWRS must contain derivatives up to third order.");

    assert(size(nurbsDersWRS,3) == nEval, ...
        "Third dimension of nurbsDersWRS must match numel(spans).");
    
    CjQ = zeros(nRows, 1);
    CjQprime = zeros(nRows, 1);
    CjQprimeprime = zeros(nRows, 1);

    for i = 1 : numel(spans)    % Evaluating at u_i
        for j = 1 : 2           % Iterate over space R2 dimensions
            
            rowIndex = 2*(i-1)+j;
            CjQ(rowIndex, 1)            = alpha_j(j)*nurbsDersWRS(j,4,i);      % alpha_j(j) * r'''
            CjQprime(rowIndex, 1)       = alpha_j(j)*1.5*nurbsDersWRS(j,3,i);  % alpha_j(j) * 1.5*r''
            CjQprimeprime(rowIndex, 1)  = alpha_j(j)*0.5*nurbsDersWRS(j,2,i);  % alpha_j(j) * 0.5*r'
        end
    end
end

