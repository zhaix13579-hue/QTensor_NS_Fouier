function report = BE2_continuous_forced_accuracy_experiment(opts)
%BE2_CONTINUOUS_FORCED_ACCURACY_EXPERIMENT Small continuous-forcing smoke run.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = experiment_config(opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, 2*pi, 2*pi);

    n = numel(cfg.dt_list);
    final_states = cell(n, 1);
    run_infos = cell(n, 1);
    errors = init_error_series(n);
    q_margin_lower = NaN(1, n);
    div_after = NaN(1, n);
    residual_ratio = NaN(1, n);
    solver_success = false(1, n);

    for k = 1:n
        dt = cfg.dt_list(k);
        params = make_params(dt);
        [final_states{k}, run_infos{k}] = run_one_dt(dt, cfg.T, ops, params, cfg.opts);
        errors = set_error_series(errors, run_infos{k}.final_errors, k);
        q_margin_lower(k) = run_infos{k}.min_q_distance_to_lower;
        div_after(k) = run_infos{k}.max_div_after_projection;
        residual_ratio(k) = run_infos{k}.max_residual_reduction_ratio;
        solver_success(k) = run_infos{k}.success;
    end

    orders = BE2_estimate_temporal_order(errors, cfg.dt_list);
    qv_roundoff = max([errors.q_l2(:); errors.v_l2(:)]) < cfg.roundoff_floor;
    v_monotone = is_monotone_decreasing(errors.v_l2);
    is_informative = all(solver_success) && v_monotone && ~qv_roundoff;

    report = struct();
    report.experiment_name = 'continuous_forced_manufactured_accuracy_smoke';
    report.experiment_only = true;
    report.model = cfg.model;
    report.startup_policy = get_option(cfg.opts, 'startup_policy', 'exact_manufactured_history');
    report.startup_policy_applied = false;
    report.startup_policy_note = ...
        'continuous-forced accuracy uses exact manufactured history, not a startup solve';
    report.Nx = cfg.Nx;
    report.Ny = cfg.Ny;
    report.T = cfg.T;
    report.dt_list = cfg.dt_list;
    report.errors = errors;
    report.orders = orders;
    report.q_orders = get_order_field(orders, 'q_l2');
    report.v_orders = get_order_field(orders, 'v_l2');
    report.vtilde_orders = get_order_field(orders, 'vtilde_l2');
    report.p_zero_mean_orders = get_order_field(orders, 'p_zero_mean_l2');
    report.gradp_orders = get_order_field(orders, 'gradp_l2');
    report.final_states = final_states;
    report.run_infos = run_infos;
    report.q_margin_summary = struct('min_distance_to_lower', min(q_margin_lower), ...
        'per_dt_distance_to_lower', q_margin_lower);
    report.divergence_summary = struct('max_div_after_projection', max(div_after), ...
        'per_dt_max_div_after_projection', div_after);
    report.solver_success = solver_success;
    report.max_residual_reduction_ratio = max(residual_ratio);
    report.is_roundoff_limited = qv_roundoff;
    report.is_informative = is_informative;
    report.notes = make_notes(report);
end

function [state, info] = run_one_dt(dt, T, ops, params, opts)
    steps = round(T / dt);
    if abs(steps * dt - T) > 1.0e-12 * max(1, T)
        error('BE2_continuous_forced_accuracy_experiment:BadDt', ...
            'dt must divide T.');
    end
    state = exact_initial_state(dt, ops, params, opts);
    max_div = 0;
    min_q_lower = inf;
    max_ratio = 0;
    success = true;
    reasons = cell(steps, 1);
    step_infos = cell(steps, 1);
    for s = 1:steps
        tn = state.t_cur;
        [state, step_info] = BE2_step2_continuous_forced_manufactured_smoke( ...
            state, tn, dt, ops, params, opts);
        step_infos{s} = step_info;
        max_div = max(max_div, step_info.div_after_projection);
        min_q_lower = min(min_q_lower, step_info.q_margin.min_distance_to_lower);
        max_ratio = max(max_ratio, step_info.residual_reduction_ratio);
        success = success && step_info.step_accepted;
        reasons{s} = step_info.reason;
    end
    exact_T = BE2_manufactured_qv_solution(T, ops, params, opts);
    final_errors = final_state_errors(state, exact_T, ops, params, opts);

    info = struct();
    info.success = success;
    info.num_steps = steps;
    info.dt = dt;
    info.T = T;
    info.step_infos = step_infos;
    info.reasons = reasons;
    info.final_errors = final_errors;
    info.max_div_after_projection = max_div;
    info.min_q_distance_to_lower = min_q_lower;
    info.max_residual_reduction_ratio = max_ratio;
end

function state = exact_initial_state(dt, ops, params, opts)
    ex_prev = BE2_manufactured_qv_solution(-dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(0, ops, params, opts);
    state = struct();
    state.q_prev = ex_prev.q;
    state.q_cur = ex_cur.q;
    state.v_prev = ex_prev.v;
    state.v_cur = ex_cur.v;
    state.p_cur = ex_cur.p;
    state.t_cur = 0.0;
    state.step = 0;
end

function err = final_state_errors(state, exact, ops, params, opts)
    dq = state.q_cur - exact.q;
    vperr = BE2_manufactured_velocity_error_norms(state.v_cur, state.p_cur, ...
        exact, ops, params, opts);
    err = struct();
    err.q_l2 = rms_norm(dq);
    err.q_linf = max(abs(dq(:)));
    err.v_l2 = vperr.v_l2;
    err.v_linf = vperr.v_linf;
    if isfield(state, 'v_tilde_new')
        exact_prev = BE2_manufactured_qv_solution(exact.t - params.dt, ops, params, opts);
        dp = exact.p - exact_prev.p;
        [dpx, dpy] = BE2_periodic_gradient(dp, ops);
        v_tilde_exact = exact.v;
        v_tilde_exact(:, :, 1) = v_tilde_exact(:, :, 1) + ...
            params.dt / (2 * params.rho_s) * dpx;
        v_tilde_exact(:, :, 2) = v_tilde_exact(:, :, 2) + ...
            params.dt / (2 * params.rho_s) * dpy;
        dvtilde = state.v_tilde_new - v_tilde_exact;
        err.vtilde_l2 = rms_norm(dvtilde);
        err.vtilde_linf = max(abs(dvtilde(:)));
    else
        err.vtilde_l2 = NaN;
        err.vtilde_linf = NaN;
    end
    err.p_zero_mean_l2 = vperr.p_zero_mean_l2;
    err.p_zero_mean_linf = vperr.p_zero_mean_linf;
    err.gradp_l2 = vperr.gradp_l2;
    err.gradp_linf = vperr.gradp_linf;
    err.div_v_l2 = vperr.div_v_l2;
    err.combined_qv_l2 = sqrt(err.q_l2.^2 + err.v_l2.^2);
end

function cfg = experiment_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'continuous_forced_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'continuous_forced_Ny', get_option(user_opts, 'Ny', 4));
    cfg.T = get_option(user_opts, 'continuous_forced_T', 4.0e-3);
    cfg.dt_list = get_option(user_opts, 'continuous_forced_dt_list', ...
        [1.0e-3, 5.0e-4, 2.5e-4]);
    cfg.dt_list = cfg.dt_list(:).';
    cfg.model = char(get_option(user_opts, 'continuous_forced_model', 'velocity_pressure_only'));
    cfg.roundoff_floor = get_option(user_opts, 'continuous_forced_roundoff_floor', 1.0e-12);
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', false, ...
        'gmres_tol', 1.0e-10, 'gmres_maxit', 40, ...
        'newton_smoke_max_iter', 4, 'newton_smoke_res_tol', 1.0e-12, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'continuous_forced_model', cfg.model, ...
        'continuous_forced_initial_guess_policy', 'history'));
    cfg.opts = override_options(cfg.opts, user_opts);
    validate_config(cfg);
end

function params = make_params(dt)
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.0, 'zeta', 0.0, 'I22', 0.0, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.0));
end

function out = override_options(out, user_opts)
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
end

function validate_config(cfg)
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_continuous_forced_accuracy_experiment:GridTooLarge', ...
            'continuous forced smoke experiment is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.dt_list) < 3
        error('BE2_continuous_forced_accuracy_experiment:NeedThreeDt', ...
            'dt_list must include at least three steps.');
    end
    for k = 1:numel(cfg.dt_list)
        steps = round(cfg.T / cfg.dt_list(k));
        if steps < 1 || steps > 32 || ...
                abs(steps * cfg.dt_list(k) - cfg.T) > 1.0e-12 * max(1, cfg.T)
            error('BE2_continuous_forced_accuracy_experiment:BadDt', ...
                'each dt must divide T with at most 32 smoke steps.');
        end
    end
end

function errors = init_error_series(n)
    fields = {'q_l2', 'v_l2', 'vtilde_l2', 'p_zero_mean_l2', 'gradp_l2', ...
        'q_linf', 'v_linf', 'vtilde_linf', 'p_zero_mean_linf', ...
        'gradp_linf', 'combined_qv_l2', 'div_v_l2'};
    errors = struct();
    for k = 1:numel(fields)
        errors.(fields{k}) = NaN(1, n);
    end
end

function errors = set_error_series(errors, err, idx)
    fields = fieldnames(errors);
    for k = 1:numel(fields)
        name = fields{k};
        if isfield(err, name) && isnumeric(err.(name))
            errors.(name)(idx) = err.(name);
        end
    end
end

function tf = is_monotone_decreasing(values)
    values = values(:);
    tf = all(isfinite(values)) && all(values >= 0) && ...
        all(diff(values) <= 1.0e-8 * max(1, values(1)));
end

function value = get_order_field(orders, name)
    value = NaN;
    if isstruct(orders) && isfield(orders, name)
        value = orders.(name);
    end
end

function text = make_notes(report)
    if report.is_roundoff_limited
        text = 'continuous forced q/v errors are near roundoff; temporal order is not informative';
    elseif report.is_informative && all(report.v_orders > 1.8)
        text = ['velocity_pressure_only continuous forced smoke shows promising ', ...
            'velocity order; this is not a production-grade BE2 claim'];
    elseif report.is_informative
        text = ['continuous forced smoke ran with decreasing velocity errors; ', ...
            'inspect observed orders'];
    else
        text = ['continuous forced smoke ran but did not produce a clean velocity ', ...
            'order trend'];
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = rms_norm(x)
    value = sqrt(mean(x(:).^2));
end
