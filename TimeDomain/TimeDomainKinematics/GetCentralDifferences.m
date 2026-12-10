function [diffs1,diffs2,diffs3] = GetCentralDifferences(vals, step)
%% PURPOSE:
% Given a n*k aray of k n-dimensional values, compute central differences
% of these values of degree 1,2,and 3
% The differences of start and end values are computed as forward and 
% backward differences respectively
% -------------------------------------------------------------------------
%% SOURCE:
% For the coefficients of difference methods, see:
% https://en.wikipedia.org/wiki/Finite_difference_coefficient
%
%% INPUT:
% vals              - a n*k array of doubles, where the k-th column 
%                     represents the k-th (n-dimensional) value 
% step              - a positive double specifying the parameter step
% -------------------------------------------------------------------------
%% OUTPUT:
% diffs1            - a n*k array of doubles specifying the first
%                     differences of vals  
% diffs2            - a n*k array of doubles specifying the second
%                     differences of vals
% diffs3            - a n*k array of doubles specifying the third
%                     differences of vals
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
dim   = size(vals,1);
count = size(vals,2);

cent_coefs1 = [-0.5, 0, 0.5];
cent_coefs2 = [1, -2.0, 1];
cent_coefs3 = [-0.5, 1, 0, -1, 0.5];

forw_coefs1 = [-1.5,2,-0.5];
forw_coefs2 = [2,-5,4,-1];
forw_coefs3 = [-2.5, 9, -12, 7, -1.5];

back_coefs1 = [0.5, -2, 1.5];
back_coefs2 = [-1, 4, -5, 2];
back_coefs3 = [1.5, -7, 12, -9, 2.5];

diffs1 = zeros(dim, count);
diffs2 = zeros(dim, count);
%% First derivative
%First difference using forward formula
diffs1(:,1)     = transpose(forw_coefs1*transpose(vals(:,1:numel(forw_coefs1))))./step;
% Middle count-2 terms using central formula
for i = 2:count-1
diffs1(:,i)     = transpose(cent_coefs1*transpose(vals(:,i-1:i+1)))./step; 
end
%Last difference using backward formula
diffs1(:,count) = transpose(back_coefs1*transpose(vals(:,(count-(numel(back_coefs1)-1)):count)))./step;
%% Second derivative
%First difference using forward formula
diffs2(:,1)     = transpose(forw_coefs2*transpose(vals(:,1:numel(forw_coefs2))))./step^(2);
% Middle count-2 terms using central formula
for i = 2:count-1
diffs2(:,i)     = transpose(cent_coefs2*transpose(vals(:,i-1:i+1)))./step^(2); 
end
%Last difference using backward formula
diffs2(:,count) = transpose(back_coefs2*transpose(vals(:,(count-(numel(back_coefs2)-1)):count)))./step^(2);
%% Third derivative
% First two differences using forward formula
diffs3(:,1)         = transpose(forw_coefs3*transpose(vals(:,1:numel(forw_coefs3))))./step^(3);
diffs3(:,2)         = transpose(forw_coefs3*transpose(vals(:,2:(numel(forw_coefs3)+1))))./step^(3);
% Middle count-4 terms using central formula
for i = 3:count-2
diffs3(:,i)         = transpose(cent_coefs3*transpose(vals(:,i-2:i+2)))./step^(3);
end
% Last two differences using backward formula
diffs3(:, count-1)  = transpose(back_coefs3*transpose(vals(:,count-1-(numel(back_coefs3)-1):count-1)))./step^(3);
diffs3(:, count)    = transpose(back_coefs3*transpose(vals(:,count-(numel(back_coefs3)-1):count)))./step^(3);
end