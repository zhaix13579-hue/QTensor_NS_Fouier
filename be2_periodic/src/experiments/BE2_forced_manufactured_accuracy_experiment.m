function report = BE2_forced_manufactured_accuracy_experiment(opts)
%BE2_FORCED_MANUFACTURED_ACCURACY_EXPERIMENT Forced coupled smoke accuracy.
%   Uses an independent manufactured Q/v/p sequence and experiment-only
%   discrete forcing.  This is not a production convergence experiment.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = experiment_config(opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, 2*pi, 2*pi);

    n = numel(cfg.dt_list);
    step_infos = cell(n, 1);
    states = cell(n, 1);
    errors = init_error_series(n);
    q_margin_lower = NaN(1, n);
    div_after = NaN(1, n);
    residual_ratio = NaN(1, n);
    solver_success = false(1, n);

    for k = 1:n
        dt = cfg.dt_list(k);
        params = make_params(dt);
        tn = cfg.T - dt;
        state_old = exact_state_for_tn(tn, dt, ops, params, cfg.opts);
        [states{k}, step_infos{k}] = BE2_step2_forced_manufactured_smoke( ...
            state_old, tn, dt, ops, params, cfg.opts);
        errors = set_error_series(errors, step_infos{k}.errors, k);
        q_margin_lower(k) = step_infos{k}.q_margin.min_distance_to_lower;
        div_after(k) = step_infos{k}.div_after_projection;
        residual_ratio(k) = step_infos{k}.residual_reduction_ratio;
        solver_success(k) = step_infos{k}.step_accepted;
    end

    orders = BE2_estimate_temporal_order(errors, cfg.dt_list);
    qv_roundoff = max([errors.q_l2(:); errors.v_l2(:)]) < cfg.roundoff_floor;
    qv_monotone = is_monotone_decreasing(errors.q_l2) && ...
        is_monotone_decreasing(errors.v_l2) && ...
        is_monotone_decreasing(errors.combined_qv_l2);
    is_informative = all(solver_success) && qv_monotone && ~qv_roundoff;

    report = struct();
    report.experiment_name = 'forced_coupled_manufactured_accuracy_smoke';
    report.experiment_only = true;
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
    report.step_infos = step_infos;
    report.states = states;
    report.q_margin_summary = struct('min_distance_to_lower', min(q_margin_lower), ...
        'per_dt_distance_to_lower', q_margin_lower);
    report.divergence_summary = struct('max_div_after_projection', max(div_after), ...
        'per_dt_div_after_projection', div_after);
    report.solver_success = solver_success;
    report.max_residual_reduction_ratio = max(residual_ratio);
    report.is_roundoff_limited = qv_roundoff;
    report.is_informative = is_informative;
    report.notes = make_notes(report);
end

function cfg = experiment_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'forced_manufactured_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'forced_manufactured_Ny', get_option(user_opts, 'Ny', 4));
    cfg.T = get_option(user_opts, 'forced_manufactured_T', 2.0e-3);
    cfg.dt_list = get_option(user_opts, 'forced_manufactured_dt_list', ...
        [1.0e-3, 5.0e-4, 2.5e-4]);
    cfg.dt_list = cfg.dt_list(:).';
    cfg.roundoff_floor = get_option(user_opts, 'forced_manufactured_roundoff_floor', 1.0e-10);
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-9, 'gmres_maxit', 40, ...
        'newton_smoke_max_iter', 8, 'newton_smoke_res_tol', 1.0e-11, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'forced_initial_guess_policy', 'perturbed_exact', ...
        'forced_initial_perturbation', 1.0e-7));
    cfg.opts = override_options(cfg.opts, user_opts);
    validate_config(cfg);
end

function params = make_params(dt)
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
end

function state = exact_state_for_tn(tn, dt, ops, params, opts)
    ex_prev = BE2_manufactured_qv_solution(tn - dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(tn, ops, params, opts);
    state = struct();
    state.q_prev = ex_prev.q;
    state.q_cur = ex_cur.q;
    state.v_prev = ex_prev.v;
    state.v_cur = ex_cur.v;
    state.p_cur = ex_cur.p;
    state.t_cur = tn;
    state.step = 0;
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
        error('BE2_forced_manufactured_accuracy_experiment:GridTooLarge', ...
            'forced manufactured smoke experiment is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.dt_list) < 3
        error('BE2_forced_manufactured_accuracy_experiment:NeedThreeDt', ...
            'dt_list must include at least three steps.');
    end
    for k = 1:numel(cfg.dt_list)
        if cfg.dt_list(k) <= 0 || cfg.dt_list(k) > cfg.T
            error('BE2_forced_manufactured_accuracy_experiment:BadDt', ...
                'each dt must be positive and no larger than T.');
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
        text = ['forced manufactured exact solution recovered to solver/roundoff ', ...
            'level; temporal order is not informative'];
    elseif report.is_informative && all(report.v_orders > 1.8) && all(report.q_orders > 1.8)
        text = ['forced manufactured smoke q/v orders look promising; this is ', ...
            'not a production-grade convergence claim'];
    elseif report.is_informative
        text = ['forced manufactured smoke ran with monotone q/v errors; inspect ', ...
            'orders and solver diagnostics'];
    else
        text = ['forced manufactured smoke ran but is not an informative temporal ', ...
            'order experiment'];
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

