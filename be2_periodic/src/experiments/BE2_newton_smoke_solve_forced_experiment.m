function [U_sol, solve_info] = BE2_newton_smoke_solve_forced_experiment( ...
    U0, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts)
%BE2_NEWTON_SMOKE_SOLVE_FORCED_EXPERIMENT Forced Newton smoke loop.
%   Experiment-only nonlinear solve for R_unforced(U)-forcing.R = 0.  The
%   matrix-free GMRES matvec uses the existing analytic coupled JVP.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U0, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops);

    U_current = U0(:);
    [R_current, terms_current] = BE2_residual_coupled_forced_experiment( ...
        U_current, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts);
    current_norm = norm(R_current(:), 2);
    [q_current, ~] = BE2_unpack_unknown_qv(U_current, ops);
    [q_ok, q_info] = BE2_is_qfield_admissible(q_current, opts);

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
            [U_trial, proposal_info] = forced_proposal_once( ...
                U_current, q_cur, q_prev, v_cur, v_prev, p_cur, ...
                forcing, ops, params, opts);

            alpha_history(end + 1, 1) = proposal_info.alpha; %#ok<AGROW>
            gmres_flags(end + 1, 1) = proposal_info.lin_info.flag; %#ok<AGROW>
            gmres_relres(end + 1, 1) = proposal_info.lin_info.relres; %#ok<AGROW>
            gmres_iters(end + 1, 1) = iteration_count(proposal_info.lin_info.iter); %#ok<AGROW>
            used_analytic_jvp = used_analytic_jvp && proposal_info.used_analytic_jvp;

            if ~proposal_info.accepted
                reason = ['proposal_rejected_' proposal_info.ls_info.reason];
                break;
            end

            [R_trial, terms_trial] = BE2_residual_coupled_forced_experiment( ...
                U_trial, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts);
            trial_norm = norm(R_trial(:), 2);
            if opts.newton_smoke_require_monotone && ...
                    ~passes_smoke_decrease(trial_norm, current_norm, opts)
                reason = 'smoke_monotone_check_failed';
                break;
            end

            U_current = U_trial;
            terms_current = terms_trial; %#ok<NASGU>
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

    U_sol = U_current;
    solve_info = struct();
    solve_info.experiment_only = true;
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
    solve_info.forcing_norm = norm(forcing.R(:), 2);
end

function [U_trial, proposal_info] = forced_proposal_once( ...
    U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts)
    U_base = U_base(:);
    op = BE2_make_forced_jvp_operator_experiment( ...
        U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts);
    R_base = op.R_base(:);
    base_norm = norm(R_base(:), 2);

    [deltaU, lin_info] = BE2_gmres_solve_jvp_correction(op, R_base, opts);
    [U_trial, alpha, ls_info] = forced_line_search( ...
        U_base, deltaU, q_cur, q_prev, v_cur, v_prev, p_cur, ...
        forcing, ops, params, opts);

    if ls_info.accepted
        R_trial = BE2_residual_coupled_forced_experiment( ...
            U_trial, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts);
        trial_norm = norm(R_trial(:), 2);
    else
        trial_norm = ls_info.trial_residual_norm;
    end

    proposal_info = struct();
    proposal_info.lin_info = lin_info;
    proposal_info.ls_info = ls_info;
    proposal_info.base_residual_norm = base_norm;
    proposal_info.trial_residual_norm = trial_norm;
    proposal_info.residual_reduction_ratio = trial_norm / max(base_norm, eps);
    proposal_info.accepted = ls_info.accepted;
    proposal_info.deltaU_norm = norm(deltaU(:), 2);
    proposal_info.alpha = alpha;
    proposal_info.used_analytic_jvp = lin_info.used_analytic_jvp;
    proposal_info.operator_R_base_norm = op.R_base_norm;
    proposal_info.linear_residual_reduction_ratio = lin_info.linear_residual_reduction_ratio;
end

function [U_trial, alpha, ls_info] = forced_line_search( ...
    U_base, deltaU, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts)
    U_base = U_base(:);
    deltaU = deltaU(:);
    R_base = BE2_residual_coupled_forced_experiment( ...
        U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts);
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
            R_trial = BE2_residual_coupled_forced_experiment( ...
                U_candidate, q_cur, q_prev, v_cur, v_prev, p_cur, ...
                forcing, ops, params, opts);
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

function validate_inputs(U0, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops)
    expected = 8 * ops.Nx * ops.Ny;
    if ~isvector(U0) || numel(U0) ~= expected
        error('BE2_newton_smoke_solve_forced_experiment:InvalidU0', ...
            'U0 must have length 8*Nx*Ny.');
    end
    if ~isstruct(forcing) || ~isfield(forcing, 'R') || numel(forcing.R) ~= expected
        error('BE2_newton_smoke_solve_forced_experiment:InvalidForcing', ...
            'forcing.R must have length 8*Nx*Ny.');
    end
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(q_prev), size(q_cur))
        error('BE2_newton_smoke_solve_forced_experiment:InvalidQHistory', ...
            'q history must be Ny-by-Nx-by-5.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(v_prev), size(v_cur))
        error('BE2_newton_smoke_solve_forced_experiment:InvalidVHistory', ...
            'v history must be Ny-by-Nx-by-3.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_newton_smoke_solve_forced_experiment:InvalidPressure', ...
            'p_cur must be Ny-by-Nx.');
    end
end
