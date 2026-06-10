function [U_sol, solve_info] = BE2_picard_smoke_solve( ...
    U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
%BE2_PICARD_SMOKE_SOLVE Experimental damped fixed-point residual iteration.
%   This smoke solver is intentionally conservative.  It is not a production
%   nonlinear solver and does not implement Newton-GMRES or derivative
%   matrix-vector products.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops);

    U = U0(:);
    max_iter = opts.picard_max_iter;
    residual_norms = NaN(max_iter + 1, 1);
    relative_residuals = NaN(max_iter + 1, 1);
    alpha_history = NaN(max_iter, 1);
    q_admissible_history = false(max_iter + 1, 1);
    reason = 'max_iter_reached';
    converged = false;
    accepted_any = false;

    for iter = 0:max_iter
        [R, ~] = BE2_residual_coupled_second_order_periodic( ...
            U, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
        residual_norm = norm(R(:), 2);
        residual_norms(iter + 1) = residual_norm;
        relative_residuals(iter + 1) = residual_norm / max(1, norm(U(:), 2));

        [q_current, v_current] = BE2_unpack_unknown_qv(U, ops);
        [q_ok, ~] = BE2_is_qfield_admissible(q_current, opts);
        q_admissible_history(iter + 1) = q_ok;
        if ~q_ok
            reason = 'current_q_inadmissible';
            break;
        end
        if relative_residuals(iter + 1) < opts.picard_res_tol
            converged = true;
            reason = 'residual_tolerance';
            break;
        end
        if iter == max_iter
            break;
        end

        [RQ, Rv] = BE2_unpack_unknown_qv(R, ops);
        dq = -opts.picard_omega_q .* RQ;
        dv = -(opts.picard_omega_v ./ max(params.rho_s, eps)) .* Rv;

        q_proposed = q_current + dq;
        [~, alpha_q, q_ls_info] = BE2_line_search_admissible_qfield(q_current, q_proposed, opts);
        if ~q_ls_info.success
            reason = 'q_line_search_failed';
            break;
        end

        [accepted, U_next, alpha, trial_norm] = residual_decrease_line_search( ...
            q_current, v_current, dq, dv, alpha_q, residual_norm, ...
            q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
        if ~accepted
            reason = 'residual_decrease_line_search_failed';
            break;
        end

        U = U_next;
        alpha_history(iter + 1) = alpha;
        accepted_any = true;
        if trial_norm < opts.picard_res_tol
            residual_norms(iter + 2) = trial_norm;
        end
    end

    last = find(isfinite(residual_norms), 1, 'last');
    if isempty(last)
        last = 1;
    end

    U_sol = U;
    solve_info = struct();
    solve_info.converged = converged;
    solve_info.iterations = max(0, last - 1);
    solve_info.residual_norms = residual_norms(1:last);
    solve_info.relative_residuals = relative_residuals(1:last);
    solve_info.alpha_history = alpha_history(isfinite(alpha_history));
    solve_info.q_admissible_history = q_admissible_history(1:last);
    solve_info.final_residual_norm = residual_norms(last);
    solve_info.initial_residual_norm = residual_norms(1);
    solve_info.accepted_any = accepted_any;
    solve_info.reason = reason;
end

function [accepted, U_trial, alpha, trial_norm] = residual_decrease_line_search( ...
    q_current, v_current, dq, dv, alpha_start, old_norm, ...
    q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
    accepted = false;
    U_trial = BE2_pack_unknown_qv(q_current, v_current);
    alpha = alpha_start;
    trial_norm = old_norm;

    for k = 1:opts.picard_max_line_search
        q_trial = q_current + alpha .* dq;
        [q_ok, ~] = BE2_is_qfield_admissible(q_trial, opts);
        if q_ok
            v_trial = v_current + alpha .* dv;
            U_candidate = BE2_pack_unknown_qv(q_trial, v_trial);
            R_trial = BE2_residual_coupled_second_order_periodic( ...
                U_candidate, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
            trial_norm = norm(R_trial(:), 2);
            if ~opts.picard_require_residual_decrease || trial_norm < old_norm
                accepted = true;
                U_trial = U_candidate;
                return;
            end
        end
        alpha = 0.5 * alpha;
        if alpha < opts.picard_min_alpha
            return;
        end
    end
end

function validate_inputs(U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops)
    if ~isvector(U0) || numel(U0) ~= 8 * ops.Nx * ops.Ny
        error('BE2_picard_smoke_solve:InvalidU0', 'U0 must have length 8*Nx*Ny.');
    end
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_picard_smoke_solve:InvalidQCur', 'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_picard_smoke_solve:InvalidQPrev', 'q_prev must match q_cur.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_picard_smoke_solve:InvalidVCur', 'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_picard_smoke_solve:InvalidVPrev', 'v_prev must match v_cur.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_picard_smoke_solve:InvalidPressure', 'p_cur must be Ny-by-Nx.');
    end
end
