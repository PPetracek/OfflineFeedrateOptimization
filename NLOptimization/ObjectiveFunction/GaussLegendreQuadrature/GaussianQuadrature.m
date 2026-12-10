function [p,w] = GaussianQuadrature(n)
%GaussianQuadrature - return the points and weights for the n-point
%gaussian quadrature

%% INPUT:
%   n                   - the number of points of the Gaussian quadrature
%                         n points are required for polynomial of order
%                         at most 2n-1 over an integral [-1,1] 
% -------------------------------------------------------------------------
%% OUTPUT:
%   p                   - nx1 vector of Gaussian quadrature points in the  
%                         interval [-1,1]
%   w                   - nx1 vector of real weights associated with the
%                         Gaussian quadrature points  
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    
    switch(n)

        case 1
            p = 0;
            w = 2;

        case 2
            p = [1/sqrt(3),...
                -1/sqrt(3)];
            
            w = [1, 1];

        case 3
            p = [0,... 
                sqrt(3/5),... 
               -sqrt(3/5)];

            w = [8/9,...
                 5/9,... 
                 5/9];

        case 4
            p = [sqrt(3/7-2/7*sqrt(6/5)),...
                -sqrt(3/7-2/7*sqrt(6/5)),...
                 sqrt(3/7+2/7*sqrt(6/5)),... 
                -sqrt(3/7+2/7*sqrt(6/5))];

            w = [(18+sqrt(30))/36,...
                 (18+sqrt(30))/36,...
                 (18-sqrt(30))/36,...
                 (18-sqrt(30))/36];

        otherwise
            error('GaussianQuadrature.m: Gaussian quadrature is only implemented up to four point implementation!')
    end
end