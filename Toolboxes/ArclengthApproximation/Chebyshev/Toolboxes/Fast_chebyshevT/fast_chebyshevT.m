function T = fast_chebyshevT(n, x) 
    % Chebyshev polynomials of the first kind
    T = real(cos(n(:)*acos(x(:)')));
end