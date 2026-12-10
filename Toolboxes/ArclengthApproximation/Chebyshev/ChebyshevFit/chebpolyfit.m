function coeffs = chebpolyfit(f_vals, deg)
% Compute Chebyshev coefficients from values at Chebyshev nodes
% f_vals must be of length deg+1

N = deg + 1;
theta = pi * (2*(0:N-1)' + 1) / (2*N);
T = cos((0:deg)' * theta');  % Each row k = T_k at each theta

coeffs = (2 / N) * T * f_vals(:);
coeffs(1) = coeffs(1) / 2;  % Adjust T_0 coefficient
end


