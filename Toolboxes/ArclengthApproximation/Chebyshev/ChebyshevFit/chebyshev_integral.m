function integral_val = chebyshev_integral(n, x)
    % Computes the integral of Chebyshev polynomial T_n(x) from -1 to x.
    
    if n == 0
        % Integral of T_0(x) = 1 from -1 to x
        integral_val = x - (-1);  % Integral of 1 is x - (-1) = x + 1
    elseif n == 1
        % Integral of T_1(x) = x from -1 to x
        integral_val = (x^2 - (-1)^2) / 2;  % Integral of x is x^2 / 2
    else
        % Use recurrence relation for n >= 2
        %integral_val = 1/(2*(n+1))*fast_chebyshevT(n+1, x) - 1/(2*(n-1))*fast_chebyshevT(n-1, x);

        integral_val = 1/(2*(n+1)) * real(cos((n+1)*acos(x))) ...
                     - 1/(2*(n-1)) * real(cos((n-1)*acos(x))) ...
                     - (-1)^n / (n^2 - 1);
    end
end

