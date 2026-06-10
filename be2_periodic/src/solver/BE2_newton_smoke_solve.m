function [U_sol, solve_info] = BE2_newton_smoke_solve( ...
    U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
%BE2_NEWTON_SMOKE_SOLVE Bounded experimental Newton-style residual loop.
%   Reuses BE2_newton_proposal_once for a small, fixed number of accepted
%   residual-decreasing proposals.  This routine does not advance time and
%   does not apply pressure projection.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops);
    prof = BE2_periodic_profile_context(opts);
    resfun = @(U) BE2_residual_coupled_second_order_periodic( ...
        U, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    resfun = BE2_profiled_residual_evaluator_wrapper(resfun, prof, opts);

    U_current = U0(:);
    [R_current, terms_current] = resfun(U_current);
    current_norm = norm(R_current(:), 2);
    [q_current, ~] = BE2_unpack_unknown_qv(U_current, ops);
    [q_ok, q_info] = BE2_is_qfield_admissible(q_current, opts);

    mon = BE2_residual_monitor_init(opts);
    mon = BE2_residual_monitor_update(mon, 0, R_current, terms_current, NaN, ...
        q_info, struct('U', U_current));

    residual_norms = current_norm;
    q_min_lambda_history = q_info.min_lambda;
    q_max_lambda_history = q_info.max_lambda;
    q_min_distance_to_lower_history = q_info.min_distance_to_lower;
    q_min_distance_to_upper_history = q_info.min_distance_to_upper;
    q_num_violations_history = q_info.num_violations;
    alpha_history = [];
    gmres_flags = [];
    gmres_relres = [];
    gmres_iters = [];
    used_analytic_jvp = true;
    converged = false;
    reason = 'max_iter_reached';
    accepted_count = 0;

    if ~q_ok
        reason = 'initial_q_inadmissible';
    elseif relative_residual(current_norm, U_current) < opts.newton_smoke_res_tol
        converged = true;
        reason = 'initial_residual_tolerance';
    else
        for k = 1:opts.newton_smoke_max_iter
            [U_trial, proposal_info] = BE2_newton_proposal_once( ...
                U_current, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);

            alpha_history(end + 1, 1) = proposal_info.alpha; %#ok<AGROW>
            gmres_flags(end + 1, 1) = proposal_info.lin_info.flag; %#ok<AGROW>
            gmres_relres(end + 1, 1) = proposal_info.lin_info.relres; %#ok<AGROW>
            gmres_iters(end + 1, 1) = iteration_count(proposal_info.lin_info.iter); %#ok<AGROW>
            used_analytic_jvp = used_analytic_jvp && proposal_info.used_analytic_jvp;

            if ~proposal_info.accepted
                reason = ['proposal_rejected_' proposal_info.ls_info.reason];
                break;
            end

            [R_trial, terms_trial] = resfun(U_trial);
            trial_norm = norm(R_trial(:), 2);
            if opts.newton_smoke_require_monotone && ...
                    ~passes_smoke_decrease(trial_norm, current_norm, opts)
                reason = 'smoke_monotone_check_failed';
                break;
            end

            U_current = U_trial;
            R_current = R_trial; %#ok<NASGU>
            terms_current = terms_trial;
            current_norm = trial_norm;
            accepted_count = accepted_count + 1;

            [q_current, ~] = BE2_unpack_unknown_qv(U_current, ops);
            [q_ok, q_info] = BE2_is_qfield_admissible(q_current, opts);
            residual_norms(end + 1, 1) = current_norm; %#ok<AGROW>
            q_min_lambda_history(end + 1, 1) = q_info.min_lambda; %#ok<AGROW>
            q_max_lambda_history(end + 1, 1) = q_info.max_lambda; %#ok<AGROW>
            q_min_distance_to_lower_history(end + 1, 1) = q_info.min_distance_to_lower; %#ok<AGROW>
            q_min_distance_to_upper_history(end + 1, 1) = q_info.min_distance_to_upper; %#ok<AGROW>
            q_num_violations_history(end + 1, 1) = q_info.num_violations; %#ok<AGROW>
            mon = BE2_residual_monitor_update(mon, accepted_count, R_trial, terms_current, ...
                proposal_info.alpha, q_info, struct('U', U_current));

            if ~q_ok
                reason = 'accepted_q_inadmissible';
                break;
            end
            if relative_residual(current_norm, U_current) < opts.newton_smoke_res_tol
                converged = true;
                reason = 'residual_tolerance';
                break;
            end
            if k == opts.newton_smoke_max_iter
                reason = 'max_iter_reached';
            end
        end
    end

    mon.reason = reason;
    mon.converged = converged;
    U_sol = U_current;

    solve_info = struct();
    solve_info.converged = converged;
    solve_info.iterations = accepted_count;
    solve_info.reason = reason;
    solve_info.initial_residual_norm = residual_norms(1);
    solve_info.final_residual_norm = residual_norms(end);
    solve_info.residual_reduction_ratio = residual_norms(end) / max(residual_norms(1), eps);
    solve_info.residual_norms = residual_norms;
    solve_info.alpha_history = alpha_history;
    solve_info.gmres_flags = gmres_flags;
    solve_info.gmres_relres = gmres_relres;
    solve_info.gmres_iters = gmres_iters;
    solve_info.q_min_lambda_history = q_min_lambda_history;
    solve_info.q_max_lambda_history = q_max_lambda_history;
    solve_info.q_min_distance_to_lower_history = q_min_distance_to_lower_history;
    solve_info.q_min_distance_to_upper_history = q_min_distance_to_upper_history;
    solve_info.q_num_violations_history = q_num_violations_history;
    solve_info.used_analytic_jvp = used_analytic_jvp;
    solve_info.monitor = mon;
end

function tf = passes_smoke_decrease(trial_norm, current_norm, opts)
    required_drop = max(0, opts.newton_smoke_min_reduction);
    target = (1 - required_drop) * current_norm;
    tf = trial_norm <= target;
end

function r = relative_residual(res_norm, U)
    r = res_norm / max(1, norm(U(:), 2));
end

function n = iteration_count(iter)
    if isempty(iter)
        n = NaN;
    else
        n = sum(double(iter(:)));
    end
end

function validate_inputs(U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops)
    expected = 8 * ops.Nx * ops.Ny;
    if ~isvector(U0) || numel(U0) ~= expected
        error('BE2_newton_smoke_solve:InvalidU0', 'U0 must have length 8*Nx*Ny.');
    end
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_newton_smoke_solve:InvalidQCur', 'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_newton_smoke_solve:InvalidQPrev', 'q_prev must match q_cur.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_newton_smoke_solve:InvalidVCur', 'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_newton_smoke_solve:InvalidVPrev', 'v_prev must match v_cur.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_newton_smoke_solve:InvalidPressure', 'p_cur must be Ny-by-Nx.');
    end
end
