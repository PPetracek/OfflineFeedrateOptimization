function coeffs = fit_chebyshev_interp(s_start, s_end, u_start, u_end, fcn_arclength, fcn_dsdu, fcn_to_fit, degree)
% Fit Chebyshev polynomial of given degree to function f_handle on [s_start, s_end]
% using interpolation at Chebyshev nodes (endpoint-inclusive)

    % % Chebyshev nodes in [-1,1]
    k = 0:degree;
    x_cheb = cos(pi * (2*k + 1) / (2*(degree+1)));

    % Chebyshev-Lobatto nodes in [-1,1] (includes endpoints)
    % k = 0:degree;
    % x_cheb = cos(pi * k / degree);

    % Map nodes to [s_start, s_end]
    u_cheb_estimates = ((u_end - u_start)/2) * x_cheb + (u_start + u_end)/2;
    u_vals= u_cheb_estimates; % Use linear approximation of exact Chebyshev node values
    
    %% Finding curve parameters corresponding to Chebyshev nodes using 
    %% Newton-Rhapson - turned off because of time requirements
    % Approximate parameter values corresponding to Chebyshev nodes s_cheb
    %s_cheb = ((s_end - s_start)/2) * x_cheb + (s_start + s_end)/2;
    %u_vals = zeros(numel(x_cheb),1);
    %for i = 1 : numel(x_cheb) 
         %u_vals(i) = ApproximateUForS(fcn_arclength,fcn_dsdu, s_cheb(i), u_cheb_estimates(i)); 
    %end

    % Evaluate function to fit at these nodes
    f_vals = fcn_to_fit(u_vals);
    
    % Convert sample values to Chebyshev coefficients - interpolation
    coeffs = chebpolyfit(f_vals(:), degree);
end