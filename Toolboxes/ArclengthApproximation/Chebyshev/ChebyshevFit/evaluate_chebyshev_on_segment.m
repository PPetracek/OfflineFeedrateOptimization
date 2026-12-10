function val = evaluate_chebyshev_on_segment(c, s_eval, s_start, s_end)
    % Scale s_eval to [-1, 1]
    x = 2 * (s_eval - s_start) / (s_end - s_start) - 1;
    T_vals = chebyshev_matrix(x(:),length(c)-1);
    val = T_vals * c;
end

