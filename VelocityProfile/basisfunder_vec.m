function dersv = basisfunder_vec(ii, pl, uu, u_knotl, nders)
% BASISFUNDER_VEC: vectorized B-spline basis function derivatives
%
% Same meaning as your basisfunder, but vectorized over all uu.
% Output layout matches your original:
%   dersv(n, :, :) is (nders+1) x (pl+1) for n-th parametric point.

    % Force column vectors
    uu = uu(:);
    ii = ii(:);
    u_knotl = u_knotl(:);

    N  = numel(uu);
    p  = pl;
    p1 = p + 1;

    % Convert to base-1 numbering of knot spans (as in your code)
    i = ii + 1;     % N x 1
    u = uu;         % N x 1

    % Allocate paged arrays: (row, col, point)
    ndu  = zeros(p1, p1, N);
    left = zeros(p1, N);
    right= zeros(p1, N);
    a    = zeros(2,  p1, N);
    ders = zeros(nders+1, p1, N);

    ndu(1,1,:) = 1;

    % --- Build ndu for all points (vectorized over N) ---
    for j = 1:p
        % left(j+1,:)  = u - U(i+1-j)
        % right(j+1,:) = U(i+j) - u
        left(j+1,:)  = (u - u_knotl(i + 1 - j)).';
        right(j+1,:) = (u_knotl(i + j) - u).';

        saved = zeros(1, N);

        for r = 0:(j-1)
            denom = right(r+2,:) + left(j-r+1,:);             % 1 x N
            ndu(j+1, r+1, :) = reshape(denom, 1,1,N);

            num  = reshape(ndu(r+1, j, :), 1, N);             % 1 x N
            temp = num ./ denom;                               % 1 x N

            ndu(r+1, j+1, :) = reshape(saved + right(r+2,:).*temp, 1,1,N);
            saved = left(j-r+1,:) .* temp;
        end

        ndu(j+1, j+1, :) = reshape(saved, 1,1,N);
    end

    % ders(1, j+1, :) = ndu(j+1, p+1, :)
    for j = 0:p
        ders(1, j+1, :) = ndu(j+1, p+1, :);
    end

    % --- Derivatives (vectorized over N) ---
    for r = 0:p
        s1 = 1; s2 = 2;
        a(:,:,:) = 0;
        a(1,1,:) = 1;

        for k = 1:nders
            d  = zeros(1, N);
            rk = r - k;
            pk = p - k;

            if r >= k
                denom = reshape(ndu(pk+2, rk+1, :), 1, N);
                a(s2,1,:) = a(s1,1,:) ./ reshape(denom, 1,1,N);
                d = reshape(a(s2,1,:), 1, N) .* reshape(ndu(rk+1, pk+1, :), 1, N);
            end

            if rk >= -1
                j1 = 1;
            else
                j1 = -rk;
            end

            if (r-1) <= pk
                j2 = k - 1;
            else
                j2 = p - r;
            end

            for j = j1:j2
                denom = reshape(ndu(pk+2, rk+j+1, :), 1, N);
                num   = reshape(a(s1, j+1, :) - a(s1, j, :), 1, N);
                aval  = num ./ denom;
                a(s2, j+1, :) = reshape(aval, 1,1,N);

                d = d + aval .* reshape(ndu(rk+j+1, pk+1, :), 1, N);
            end

            if r <= pk
                denom = reshape(ndu(pk+2, r+1, :), 1, N);
                aval  = -reshape(a(s1, k, :), 1, N) ./ denom;
                a(s2, k+1, :) = reshape(aval, 1,1,N);

                d = d + aval .* reshape(ndu(r+1, pk+1, :), 1, N);
            end

            ders(k+1, r+1, :) = reshape(d, 1,1,N);

            % swap rows s1 and s2
            tmp = s1; s1 = s2; s2 = tmp;
        end
    end

    % --- Multiply by factorial-like factors (same as your code) ---
    rf = p;
    for k = 1:nders
        ders(k+1,:,:) = ders(k+1,:,:) * rf;
        rf = rf * (p - k);
    end

    % Match original output layout: dersv(jj,:,:) = ders
    % ders is (nders+1) x (p+1) x N  ->  N x (nders+1) x (p+1)
    dersv = permute(ders, [3 1 2]);
end

