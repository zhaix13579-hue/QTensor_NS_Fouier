function [state1, startup_info] = BE2_step1_startup_periodic(state0, ops, params, opts)
%BE2_STEP1_STARTUP_PERIODIC Startup-only periodic first-order step.
%   Advances (q^0,v^0,p^0) to (q^1,v^1,p^1) for use as second-order history.
%   This is not a trajectory runner and it is not a second-order production
%   stepper.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    formula = step1_formula(opts);
    validate_state0(state0, ops);

    q0 = state0.q_cur;
    v0 = state0.v_cur;
    p0 = state0.p_cur;
    qv_old = BE2_pack_unknown_qv(q0, v0);
    closure_old = BE2_closure_from_qbar_periodic(q0, params, opts);

    qv_current = qv_old;
    [R_current, terms_current] = step1_residual(formula, ...
        qv_current, qv_old, p0, closure_old, ops, params, opts);
    residual_norms = norm(R_current(:), 2);
    initial_norm = residual_norms(1);
    alpha_history = [];
    gmres_flags = [];
    gmres_relres = [];
    gmres_iters = [];
    converged = relative_residual(initial_norm, qv_current) <= opts.newton_smoke_res_tol;
    reason = choose_initial_reason(converged);
    used_analytic_jvp = true;
    accepted_count = 0;

    for it = 1:opts.newton_smoke_max_iter
        if converged
            break;
        end

        op = make_step1_operator(formula, qv_current, qv_old, p0, ...
            closure_old, ops, params, opts);
        [deltaU, lin_info] = BE2_gmres_solve_jvp_correction(op, op.R_base, opts);
        gmres_flags(end + 1, 1) = lin_info.flag; %#ok<AGROW>
        gmres_relres(end + 1, 1) = lin_info.relres; %#ok<AGROW>
        gmres_iters(end + 1, 1) = iteration_count(lin_info.iter); %#ok<AGROW>
        used_analytic_jvp = used_analytic_jvp && lin_info.used_analytic_jvp;

        [qv_trial, alpha, ls_info] = line_search_step1( ...
            formula, qv_current, deltaU, qv_old, p0, closure_old, ops, params, opts);
        alpha_history(end + 1, 1) = alpha; %#ok<AGROW>

        if ~ls_info.accepted
            reason = ['line_search_' ls_info.reason];
            break;
        end

        qv_current = qv_trial;
        accepted_count = accepted_count + 1;
        [R_current, terms_current] = step1_residual(formula, ...
            qv_current, qv_old, p0, closure_old, ops, params, opts);
        residual_norms(end + 1, 1) = norm(R_current(:), 2); %#ok<AGROW>
        if relative_residual(residual_norms(end), qv_current) <= opts.newton_smoke_res_tol
            converged = true;
            reason = 'residual_tolerance';
            break;
        end
        reason = 'max_iter_reached';
    end

    [q1, v_tilde1] = BE2_unpack_unknown_qv(qv_current, ops);
    div_before = BE2_periodic_divergence(v_tilde1, ops);
    [v1, p1, proj_info] = BE2_project_velocity_first_order(v_tilde1, p0, ops, params);
    div_after = BE2_periodic_divergence(v1, ops);
    q_margin = BE2_q_margin_diagnostics(q1, opts);

    state1 = struct();
    state1.q_prev = q0;
    state1.q_cur = q1;
    state1.v_prev = v0;
    state1.v_cur = v1;
    state1.p_cur = p1;
    state1.v_tilde_new = v_tilde1;
    state1.t_cur = get_state_time(state0) + params.dt;
    state1.step = 1;

    startup_info = struct();
    startup_info.source = startup_source(formula);
    startup_info.step1_formula = formula;
    startup_info.startup_only = true;
    startup_info.converged = converged;
    startup_info.reason = reason;
    startup_info.initial_residual_norm = initial_norm;
    startup_info.final_residual_norm = residual_norms(end);
    startup_info.relative_residual = relative_residual(residual_norms(end), qv_current);
    startup_info.residual_reduction_ratio = residual_norms(end) / max(initial_norm, eps);
    startup_info.residual_norms = residual_norms;
    startup_info.newton_iterations = accepted_count;
    startup_info.gmres_iterations = sum(gmres_iters(isfinite(gmres_iters)));
    startup_info.gmres_flags = gmres_flags;
    startup_info.gmres_relres = gmres_relres;
    startup_info.gmres_iters = gmres_iters;
    startup_info.alpha_history = alpha_history;
    startup_info.q_admissible = q_margin.is_admissible;
    startup_info.q_margin = q_margin;
    startup_info.div_before_projection = norm(div_before(:), 2);
    startup_info.div_after_projection = norm(div_after(:), 2);
    startup_info.pressure_mean = mean(p1(:));
    startup_info.proj_info = proj_info;
    startup_info.used_first_order_projection = true;
    startup_info.used_analytic_jvp = used_analytic_jvp;
    startup_info.closure_old_projection_count = closure_old.proj_info.projection_count;
    startup_info.final_terms = terms_current;
end

function op = make_step1_operator(formula, qv_base, qv_old, p_old, closure_old, ops, params, opts)
    R_base = step1_residual(formula, qv_base, qv_old, p_old, closure_old, ops, params, opts);
    op = struct();
    op.apply = @(dU) step1_jvp(formula, dU, qv_base, qv_old, closure_old, ops, params, opts);
    op.size = [numel(qv_base), numel(qv_base)];
    op.R_base = R_base(:);
    op.R_base_norm = norm(R_base(:), 2);
    op.used_analytic_jvp = true;
end

function [qv_trial, alpha, ls_info] = line_search_step1( ...
    formula, qv_base, deltaU, qv_old, p_old, closure_old, ops, params, opts)
    base_R = step1_residual(formula, qv_base, qv_old, p_old, closure_old, ops, params, opts);
    base_norm = norm(base_R(:), 2);
    alpha = 1.0;
    qv_trial = qv_base;
    accepted = false;
    reason = 'minimum_alpha_reached';
    trial_norm = NaN;
    q_ok = false;
    q_info = struct();

    for k = 1:opts.newton_max_line_search
        candidate = qv_base + alpha .* deltaU(:);
        [q_candidate, ~] = BE2_unpack_unknown_qv(candidate, ops);
        [q_ok, q_info] = BE2_is_qfield_admissible(q_candidate, opts);
        if ~q_ok
            reason = 'inadmissible_q';
        else
            R_trial = step1_residual(formula, candidate, qv_old, p_old, closure_old, ops, params, opts);
            trial_norm = norm(R_trial(:), 2);
            if ~opts.newton_require_residual_decrease || trial_norm < base_norm
                qv_trial = candidate;
                accepted = true;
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

    ls_info = struct();
    ls_info.accepted = accepted;
    ls_info.reason = reason;
    ls_info.alpha = alpha;
    ls_info.base_residual_norm = base_norm;
    ls_info.trial_residual_norm = trial_norm;
    ls_info.q_admissible = q_ok;
    if isfield(q_info, 'min_lambda')
        ls_info.q_min_lambda = q_info.min_lambda;
        ls_info.q_max_lambda = q_info.max_lambda;
    else
        ls_info.q_min_lambda = NaN;
        ls_info.q_max_lambda = NaN;
    end
end

function formula = step1_formula(opts)
    formula = 'fft_normalized';
    if isfield(opts, 'step1_startup_formula') && ~isempty(opts.step1_startup_formula)
        formula = char(opts.step1_startup_formula);
    end
    allowed = {'fft_normalized', 'full_parameter_first_order'};
    if ~any(strcmp(formula, allowed))
        error('BE2_step1_startup_periodic:UnknownFormula', ...
            'unknown step1_startup_formula "%s".', formula);
    end
end

function [R, terms] = step1_residual(formula, qv_new, qv_old, p_old, closure_old, ops, params, opts)
    switch formula
        case 'fft_normalized'
            [R, terms] = BE2_residual_step1_periodic( ...
                qv_new, qv_old, p_old, closure_old, ops, params, opts);
        case 'full_parameter_first_order'
            [q_old, v_old] = BE2_unpack_unknown_qv(qv_old, ops);
            [R, terms] = BE2_residual_step1_full_parameter_periodic( ...
                qv_new, q_old, v_old, p_old, closure_old, ops, params, opts);
    end
end

function Jw = step1_jvp(formula, w, qv_new, qv_old, closure_old, ops, params, opts)
    switch formula
        case 'fft_normalized'
            Jw = BE2_jvp_step1_periodic(w, qv_new, qv_old, closure_old, ops, params, opts);
        case 'full_parameter_first_order'
            [q_old, v_old] = BE2_unpack_unknown_qv(qv_old, ops);
            p_old = [];
            Jw = BE2_jvp_step1_full_parameter_periodic(w, qv_new, q_old, ...
                v_old, p_old, closure_old, ops, params, opts);
    end
end

function source = startup_source(formula)
    if strcmp(formula, 'full_parameter_first_order')
        source = 'full_parameter_first_order_startup';
    else
        source = 'fft_first_order_startup';
    end
end

function r = relative_residual(res_norm, U)
    r = res_norm / max(1, norm(U(:), 2));
end

function reason = choose_initial_reason(converged)
    if converged
        reason = 'initial_residual_tolerance';
    else
        reason = 'max_iter_reached';
    end
end

function n = iteration_count(iter)
    if isempty(iter)
        n = NaN;
    else
        n = sum(double(iter(:)));
    end
end

function t = get_state_time(state0)
    t = 0;
    if isfield(state0, 't_cur') && ~isempty(state0.t_cur)
        t = state0.t_cur;
    end
end

function validate_state0(state0, ops)
    required = {'q_cur', 'v_cur', 'p_cur'};
    for k = 1:numel(required)
        if ~isstruct(state0) || ~isfield(state0, required{k})
            error('BE2_step1_startup_periodic:MissingStateField', ...
                'state0.%s is required.', required{k});
        end
    end
    if ndims(state0.q_cur) ~= 3 || ~isequal(size(state0.q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_step1_startup_periodic:InvalidQ', ...
            'state0.q_cur must be Ny-by-Nx-by-5.');
    end
    if ndims(state0.v_cur) ~= 3 || ~isequal(size(state0.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_step1_startup_periodic:InvalidV', ...
            'state0.v_cur must be Ny-by-Nx-by-3.');
    end
    if ~ismatrix(state0.p_cur) || ~isequal(size(state0.p_cur), [ops.Ny, ops.Nx])
        error('BE2_step1_startup_periodic:InvalidP', ...
            'state0.p_cur must be Ny-by-Nx.');
    end
end
