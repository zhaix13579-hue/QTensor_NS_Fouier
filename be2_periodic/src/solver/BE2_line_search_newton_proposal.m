function [U_trial, alpha, ls_info] = BE2_line_search_newton_proposal( ...
    U_base, deltaU, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
%BE2_LINE_SEARCH_NEWTON_PROPOSAL Backtrack a single Newton correction proposal.
%   U_trial = U_base + alpha*deltaU.  The q part is only checked for
%   admissibility; it is never projected.  A trial is accepted when it is
%   admissible and satisfies the configured coupled residual decrease test.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U_base, deltaU, q_cur, q_prev, v_cur, v_prev, p_cur, ops);
    prof = BE2_periodic_profile_context(opts);
    resfun = @(U) BE2_residual_coupled_second_order_periodic( ...
        U, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    resfun = BE2_profiled_residual_evaluator_wrapper(resfun, prof, opts);

    U_base = U_base(:);
    deltaU = deltaU(:);
    R_base = resfun(U_base);
    base_norm = norm(R_base(:), 2);

    accepted = false;
    alpha = 1.0;
    U_trial = U_base;
    trial_norm = NaN;
    q_info = empty_q_info();
    reason = 'minimum_alpha_reached';
    alpha_history = NaN(opts.newton_max_line_search, 1);
    trial_norm_history = NaN(opts.newton_max_line_search, 1);
    q_admissible_history = false(opts.newton_max_line_search, 1);

    for k = 1:opts.newton_max_line_search
        U_candidate = U_base + alpha .* deltaU;
        [q_trial, ~] = BE2_unpack_unknown_qv(U_candidate, ops);
        [q_ok, q_info] = BE2_is_qfield_admissible(q_trial, opts);

        alpha_history(k) = alpha;
        q_admissible_history(k) = q_ok;
        if ~q_ok
            reason = 'inadmissible_q';
        else
            R_trial = resfun(U_candidate);
            trial_norm = norm(R_trial(:), 2);
            trial_norm_history(k) = trial_norm;

            if residual_decrease_ok(trial_norm, base_norm, alpha, opts)
                accepted = true;
                U_trial = U_candidate;
                reason = 'accepted';
                break;
            end
            reason = 'residual_not_decreased';
        end

        alpha = 0.5 * alpha;
        if alpha < opts.newton_min_alpha
            break;
        end
    end

    if ~accepted
        alpha = max(alpha, 0);
    end

    ls_info = struct();
    ls_info.accepted = accepted;
    ls_info.alpha = alpha;
    ls_info.num_backtracks = count_backtracks(alpha_history);
    ls_info.reason = reason;
    ls_info.base_residual_norm = base_norm;
    ls_info.trial_residual_norm = trial_norm;
    ls_info.q_admissible = logical(q_info.ok);
    ls_info.q_min_lambda = q_info.min_lambda;
    ls_info.q_max_lambda = q_info.max_lambda;
    ls_info.alpha_history = alpha_history(isfinite(alpha_history));
    ls_info.trial_residual_norm_history = trial_norm_history(isfinite(trial_norm_history));
    ls_info.q_admissible_history = q_admissible_history(isfinite(alpha_history));
end

function ok = residual_decrease_ok(trial_norm, base_norm, alpha, opts)
    if ~opts.newton_require_residual_decrease
        ok = true;
        return;
    end
    c = opts.newton_armijo_c;
    if c > 0
        target = max(0, 1 - c * alpha) * base_norm;
        ok = trial_norm <= target;
    else
        ok = trial_norm < base_norm;
    end
end

function n = count_backtracks(alpha_history)
    tried = nnz(isfinite(alpha_history));
    n = max(0, tried - 1);
end

function info = empty_q_info()
    info = struct();
    info.ok = false;
    info.min_lambda = NaN;
    info.max_lambda = NaN;
end

function validate_inputs(U_base, deltaU, q_cur, q_prev, v_cur, v_prev, p_cur, ops)
    expected = 8 * ops.Nx * ops.Ny;
    if ~isvector(U_base) || numel(U_base) ~= expected
        error('BE2_line_search_newton_proposal:InvalidUBase', ...
            'U_base must have length 8*Nx*Ny.');
    end
    if ~isvector(deltaU) || numel(deltaU) ~= expected
        error('BE2_line_search_newton_proposal:InvalidDeltaU', ...
            'deltaU must have length 8*Nx*Ny.');
    end
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_line_search_newton_proposal:InvalidQCur', 'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_line_search_newton_proposal:InvalidQPrev', 'q_prev must match q_cur.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_line_search_newton_proposal:InvalidVCur', 'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_line_search_newton_proposal:InvalidVPrev', 'v_prev must match v_cur.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_line_search_newton_proposal:InvalidPressure', 'p_cur must be Ny-by-Nx.');
    end
end
