function [Coefficients, Indices] = FitFCMonotonicPolynomialAux_C(nurbs_curve, Uvalues, Lvalues, mean_square_error, Coefficients, Indices, startIndex)
    % Degree of the Bernstein polynomial
    degree = 5;

    % Fit monotonic Bernstein polynomial: u = P(s)
    [Coefs, Values] = FitFCMonotonicPolynomial_C(nurbs_curve, Uvalues, Lvalues, degree);

    % Compute MSE between actual Uvalues and fitted Values
    square_error = mean((Uvalues - Values).^2);

    % Both subintervals must have size >= (degree + 1) * 2 - 1
    if (square_error < mean_square_error || numel(Uvalues) < 2 * (degree + 1) - 1)
        Coefficients = [Coefficients, Coefs(:)];
        Indices = [Indices, (startIndex + numel(Uvalues) - 1)];
        return;
    else
        subintervalSizeLeft = ceil(numel(Uvalues) / 2);
        startIndexLeft = startIndex;
        startIndexRight = startIndex + subintervalSizeLeft - 1;

        UvaluesLeft  = Uvalues(1 : subintervalSizeLeft);
        LvaluesLeft  = Lvalues(1 : subintervalSizeLeft);
        UvaluesRight = Uvalues(subintervalSizeLeft : end);
        LvaluesRight = Lvalues(subintervalSizeLeft : end);

        [Coefficients, Indices] = FitFCMonotonicPolynomialAux_C(...
            nurbs_curve, UvaluesLeft, LvaluesLeft, mean_square_error, ...
            Coefficients, Indices, startIndexLeft);

        [Coefficients, Indices] = FitFCMonotonicPolynomialAux_C(...
            nurbs_curve, UvaluesRight, LvaluesRight, mean_square_error, ...
            Coefficients, Indices, startIndexRight);
    end
end

