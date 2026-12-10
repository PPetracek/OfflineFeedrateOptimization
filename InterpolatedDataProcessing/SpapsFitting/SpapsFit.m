function [curve] = SpapsFit(samples,tol_fit,sample_weights)
%SPAPSFIT Fit a spline to a polyline using the spaps function and arclength
%parametrization of the polyline
%% IMPLEMENTATION:

    if nargin < 3 | isempty(sample_weights)
        sample_weights = ones(size(samples,1),1);
    end

    % Arclength parametrization of polyline
    Lengths = cumsum([0;sqrt(sum(diff(samples,1).^2,2))]);
    L = Lengths(end); 
    t = Lengths./L;

    % Check for any clusters of essentially identical points.
    % Drop any such points. They do not provide important information about
    % the path geometry and, more importantly, they make the fitting
    % procedure ill-conditioned.
    keep = [true; diff(t) > 1e-12];          
    t = t(keep);
    xy = samples(keep,1:2);

    % Filter weights consistently with retained samples
    sample_weights = sample_weights(keep);
    sample_weights = transpose(sample_weights(:)); % row vector

    sample_weights = sample_weights./mean(sample_weights);

    % Uniform weights corresponding to the prescribed fit tolerance 
    %NumSamples = size(xy,1);
    weights = sample_weights./(tol_fit^2);

    % The residual weight is approximately sum_i(||r_i||^2/tol_fit^2)<=1
    % Or, equivalently sum_i(||r_i||^2)<tol_fit^2
    % Order of the derivative to be minimized as part of the objective
    % This choice determines the degree of the output spline
    % m = 1 : linear 
    % m = 2 : cubic
    % m = 3 : quintic
    m = 2;
    curve = spaps(t,transpose(xy),1,weights,m);
end

