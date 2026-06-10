function report = BE2_full_continuous_forced_accuracy_experiment(opts)
%BE2_FULL_CONTINUOUS_FORCED_ACCURACY_EXPERIMENT Full BE2 manufactured solve.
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
    qbar_projection_count = NaN(1, n);
    forcing_projection_count = NaN(1, n);
    solver_success = false(1, n);

    for k = 1:n
        dt = cfg.dt_list(k);
        params = make_params(dt);
        state0 = BE2_make_full_forced_exact_history(cfg.t0, dt, ops, params, cfg.opts);
        [final_states{k}, run_infos{k}] = ...
            BE2_run_short_full_continuous_forced_manufactured( ...
            state0, dt, cfg.T, ops, params, cfg.opts);
        errors = set_error_series(errors, run_infos{k}.final_errors, k);
        q_margin_lower(k) = run_infos{k}.min_q_distance_to_lower;
        div_after(k) = run_infos{k}.max_div_after_projection;
        residual_ratio(k) = run_infos{k}.max_residual_reduction_ratio;
        qbar_projection_count(k) = run_infos{k}.max_qbar_projection_count;
        forcing_projection_count(k) = run_infos{k}.max_forcing_projection_count;
        solver_success(k) = run_infos{k}.success;
    end

    orders = BE2_estimate_temporal_order(errors, cfg.dt_list);
    qv_roundoff = max([errors.q_l2(:); errors.v_l2(:)]) < cfg.roundoff_floor;
    qv_finite = all(isfinite([errors.q_l2(:); errors.v_l2(:); errors.vtilde_l2(:)]));
    is_informative = all(solver_success) && qv_finite && ~qv_roundoff;

    report = struct();
    report.experiment_name = 'full_be2_continuous_forced_manufactured_accuracy_smoke';
    report.experiment_only = true;
    report.model = 'full_be2_continuous_forced';
    report.Nx = cfg.Nx;
    report.Ny = cfg.Ny;
    report.T = cfg.T;
    report.t0 = cfg.t0;
    report.startup_mode = 'exact_history';
    report.startup_policy_applied = false;
    report.startup_note = ['exact manufactured history isolates the full BE2 ', ...
        'time-discretization smoke solve'];
    report.dt_list = cfg.dt_list;
    report.errors = errors;
    report.q_errors = errors.q_l2;
    report.v_errors = errors.v_l2;
    report.vtilde_errors = errors.vtilde_l2;
    report.p_zero_mean_errors = errors.p_zero_mean_l2;
    report.gradp_errors = errors.gradp_l2;
    report.combined_qv_errors = errors.combined_qv_l2;
    report.orders = orders;
    report.q_orders = get_order_field(orders, 'q_l2');
    report.v_orders = get_order_field(orders, 'v_l2');
    report.vtilde_orders = get_order_field(orders, 'vtilde_l2');
    report.combined_qv_orders = get_order_field(orders, 'combined_qv_l2');
    report.p_zero_mean_orders = get_order_field(orders, 'p_zero_mean_l2');
    report.gradp_orders = get_order_field(orders, 'gradp_l2');
    report.final_states = final_states;
    report.run_infos = run_infos;
    report.q_margin_summary = struct('min_distance_to_lower', min(q_margin_lower), ...
        'per_dt_distance_to_lower', q_margin_lower);
    report.divergence_summary = struct('max_div_after_projection', max(div_after), ...
        'per_dt_max_div_after_projection', div_after);
    report.projection_summary = struct('max_qbar_projection_count', max(qbar_projection_count), ...
        'max_forcing_projection_count', max(forcing_projection_count), ...
        'per_dt_qbar_projection_count', qbar_projection_count, ...
        'per_dt_forcing_projection_count', forcing_projection_count);
    report.solver_success = solver_success;
    report.max_residual_reduction_ratio = max(residual_ratio);
    report.is_roundoff_limited = qv_roundoff;
    report.is_informative = is_informative;
    report.notes = make_notes(report);
end

function cfg = experiment_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'full_continuous_forced_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'full_continuous_forced_Ny', get_option(user_opts, 'Ny', 4));
    cfg.T = get_option(user_opts, 'full_continuous_forced_T', 2.0e-3);
    cfg.t0 = get_option(user_opts, 'full_continuous_forced_t0', 0.0);
    cfg.dt_list = get_option(user_opts, 'full_continuous_forced_dt_list', ...
        [1.0e-3, 5.0e-4, 2.5e-4]);
    cfg.dt_list = cfg.dt_list(:).';
    cfg.roundoff_floor = get_option(user_opts, 'full_continuous_forced_roundoff_floor', 1.0e-12);
    cfg.opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3, ...
        'gmres_tol', 1.0e-11, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-13, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'full_continuous_forced_initial_guess_policy', 'exact_perturbed', ...
        'full_continuous_forced_initial_perturbation', 1.0e-7));
    cfg.opts = override_options(cfg.opts, user_opts);
    validate_config(cfg);
end

function params = make_params(dt)
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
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
        error('BE2_full_continuous_forced_accuracy_experiment:GridTooLarge', ...
            'full forced manufactured smoke experiment is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.dt_list) < 3
        error('BE2_full_continuous_forced_accuracy_experiment:NeedThreeDt', ...
            'dt_list must include at least three values.');
    end
    for k = 1:numel(cfg.dt_list)
        steps = round(cfg.T / cfg.dt_list(k));
        if steps < 1 || steps > 32 || ...
                abs(steps * cfg.dt_list(k) - cfg.T) > 1.0e-12 * max(1, cfg.T)
            error('BE2_full_continuous_forced_accuracy_experiment:BadDt', ...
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

function value = get_order_field(orders, name)
    value = NaN;
    if isstruct(orders) && isfield(orders, name)
        value = orders.(name);
    end
end

function text = make_notes(report)
    last_q = last_finite(report.q_orders);
    last_v = last_finite(report.v_orders);
    if report.is_roundoff_limited
        text = 'full BE2 forced manufactured q/v errors are near roundoff; temporal order is not informative';
    elseif ~all(report.solver_success)
        text = 'full BE2 forced manufactured smoke ran with solver failures; inspect per-step diagnostics';
    elseif report.projection_summary.max_qbar_projection_count ~= 0 || ...
            report.projection_summary.max_forcing_projection_count ~= 0
        text = 'qbar projection occurred; full forced manufactured order trend is contaminated';
    elseif report.is_informative && all(isfinite([last_q, last_v])) && ...
            min([last_q, last_v]) > 1.7
        text = ['full BE2 continuous-forced manufactured smoke shows promising ', ...
            'q/v order; this is not a production-grade validation'];
    elseif report.is_informative
        text = ['full BE2 continuous-forced manufactured smoke ran; q/v order ', ...
            'trend should be inspected'];
    else
        text = 'full BE2 continuous-forced manufactured smoke is not informative';
    end
end

function value = last_finite(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
