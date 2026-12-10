function [v, details] = maxViolationAll(x, A, b, Aeq, beq, lb, ub, nonlin_con)
%MAXVIOLATIONALL  Scalar feasibility metric for fmincon post-processing / termination.
%
% Returns:
%   v >= 0 : max constraint violation (0 means feasible)
% Optional:
%   details: struct with per-family maxima and indices

    v = 0;
    details = struct();

    % ---------- Linear inequalities: A*x <= b ----------
    if ~isempty(A)
        r = A*x - b;                 % can be sparse A
        rpos = max(r, 0);
        [v_lin, idx_lin] = max(rpos);
        v = max(v, v_lin);
        details.lin = v_lin;
        details.lin_idx = idx_lin;
    else
        details.lin = 0;
        details.lin_idx = [];
    end

    % ---------- Bounds: lb <= x <= ub ----------
    v_lb = 0; idx_lb = [];
    v_ub = 0; idx_ub = [];

    if ~isempty(lb)
        r = lb - x;
        rpos = max(r, 0);
        [v_lb, idx_lb] = max(rpos);
        v = max(v, v_lb);
    end
    if ~isempty(ub)
        r = x - ub;
        rpos = max(r, 0);
        [v_ub, idx_ub] = max(rpos);
        v = max(v, v_ub);
    end
    details.lb = v_lb; details.lb_idx = idx_lb;
    details.ub = v_ub; details.ub_idx = idx_ub;

    % ---------- Linear equalities: Aeq*x == beq ----------
    if ~isempty(Aeq)
        r = Aeq*x - beq;
        rabs = abs(r);
        [v_eq, idx_eq] = max(rabs);
        v = max(v, v_eq);
        details.eq = v_eq;
        details.eq_idx = idx_eq;
    else
        details.eq = 0;
        details.eq_idx = [];
    end

    % ---------- Nonlinear constraints: c(x)<=0, ceq(x)=0 ----------
    if ~isempty(nonlin_con)
        [c, ceq] = nonlin_con(x);

        v_nl = 0; idx_nl = [];
        if ~isempty(c)
            cpos = max(c, 0);
            [v_nl, idx_nl] = max(cpos);
            v = max(v, v_nl);
        end

        v_nleq = 0; idx_nleq = [];
        if ~isempty(ceq)
            ceqabs = abs(ceq);
            [v_nleq, idx_nleq] = max(ceqabs);
            v = max(v, v_nleq);
        end

        details.nl = v_nl;       details.nl_idx = idx_nl;
        details.nleq = v_nleq;   details.nleq_idx = idx_nleq;
    else
        details.nl = 0; details.nl_idx = [];
        details.nleq = 0; details.nleq_idx = [];
    end

    % ---------- Guard ----------
    if ~isfinite(v)
        v = inf;
    end
end

