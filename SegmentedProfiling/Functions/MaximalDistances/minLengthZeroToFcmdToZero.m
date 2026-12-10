function Lmin = minLengthZeroToFcmdToZero(Fcmd, Amax, Jmax)

    F = Fcmd;
    A = Amax;
    J = Jmax;

    if isempty(J) || ~isfinite(J) || J <= 0
        % Acceleration-limited only
        Lmin = F^2 / A;
        return;
    end

    if F >= A^2 / J
        % Acceleration plateau is reached
        Lmin = F^2 / A + F*A / J;
    else
        % Triangular acceleration profile
        Lmin = 2 * F^(3/2) / sqrt(J);
    end
end

