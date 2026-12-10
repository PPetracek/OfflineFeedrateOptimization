function segments = recurse_segment(s, du_ds, deg, f_handle, tol_p, tol_int, i_start, i_end)
    s_start = s(i_start);
    s_end = s(i_end);
    s_seg = s(i_start:i_end);
    du_ds_seg = du_ds(i_start:i_end);

    [c, T_fun] = fit_chebyshev_poly(s_seg, du_ds_seg, s_start, s_end, deg);

    [c] = fit_chebyshev_interp(s_start,s_end,f_handle,deg);

    % Evaluate fitted polynomial at segment points
    approx = T_fun(s_seg);
    err_pointwise = max(abs(approx - du_ds_seg));

    % Estimate integral of the fit and compare with known change in u
    u_true = cumtrapz(s_seg, du_ds_seg);
    u_fit = cumtrapz(s_seg, approx);
    err_integral = abs(u_fit(end) - u_true(end));

    if err_pointwise < tol_p && err_integral < tol_int
        % Accept the segment
        segments = struct('s_start', s_start, 's_end', s_end, ...
                          'coeffs', c, 'degree', deg);
    else
        % Subdivide and recurse
        i_mid = floor((i_start + i_end)/2);
        segments_left = recurse_segment(s, du_ds, deg, tol_p, tol_int, i_start, i_mid);
        segments_right = recurse_segment(s, du_ds, deg, tol_p, tol_int, i_mid, i_end);
        segments = [segments_left, segments_right];
    end
end

