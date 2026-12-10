function [Coefs, Values] = FitFCMonotonicPolynomial_C(nurbs_curve, Uvalues, Lvalues, degree)
% Fits a monotonic Bernstein polynomial u(s) using Lvalues → Uvalues

    alpha_1 = 1e-6; % Penalization for deviation from du/ds values at approximated points
    alpha_2 = 1e-9; % Penalization for deviation from d2u/ds2 values at approximated points
    [Coefs, uhat] = FitBernsteinWithDerivativesScaled(nurbs_curve, Lvalues, Uvalues, degree, alpha_1, alpha_2);
    Values = uhat(Lvalues);  % Re-evaluate the fit on the original s-values
end

