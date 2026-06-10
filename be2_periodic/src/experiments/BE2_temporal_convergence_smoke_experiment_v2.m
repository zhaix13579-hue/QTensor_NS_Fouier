function report = BE2_temporal_convergence_smoke_experiment_v2(opts)
%BE2_TEMPORAL_CONVERGENCE_SMOKE_EXPERIMENT_V2 q/v-focused smoke protocol.
%   Pressure is reported separately and does not enter the primary q/v norm.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = experiment_config(opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, 2*pi, 2*pi);
    strategy = BE2_reference_solution_strategy(cfg.dt_list, cfg.T, cfg.opts);
    all_dt = strategy.all_dt;
    nrun = numel(all_dt);
    run_outputs = cell(nrun, 1);
    run_infos = cell(nrun, 1);
    startup_infos = cell(nrun, 1);
    final_states = cell(nrun, 1);

    for k = 1:nrun
        params = make_params(all_dt(k));
        run_opts = cfg.opts;
        state0 = BE2_make_convergence_initial_state(ops, params, run_opts);
        [state_start, startup_infos{k}] = BE2_apply_startup_policy( ...
            state0, ops, params, run_opts);
        remaining_T = cfg.T - startup_infos{k}.startup_dt_consumed;
        if remaining_T > 0
            run_opts.convergence_T = remaining_T;
            run_opts.convergence_max_steps = cfg.max_steps;
            [run_outputs{k}, run_infos{k}] = BE2_run_short_newton_smoke_trajectory( ...
                state_start, ops, params, run_opts);
            final_states{k} = run_outputs{k}.final_state;
        else
            [run_outputs{k}, run_infos{k}] = startup_only_output(state_start, startup_infos{k}, params, cfg.T);
            final_states{k} = state_start;
        end
    end

    ref = final_states{end};
    ncmp = numel(cfg.dt_list);
    error_by_level = init_error_by_level(ncmp);
    error_series = init_error_series(ncmp);
    for k = 1:ncmp
        err = BE2_compute_state_error_norms_v2(final_states{k}, ref, ops, ...
            make_params(cfg.dt_list(k)), cfg.opts);
        error_by_level(k) = err;
        error_series = set_error_series(error_series, err, k);
    end

    orders = BE2_estimate_temporal_order(error_series, cfg.dt_list);
    qv_monotone = is_monotone_decreasing(error_series.q_l2) && ...
        is_monotone_decreasing(error_series.v_l2) && ...
        is_monotone_decreasing(error_series.combined_qv_l2);
    pressure_monotone = is_monotone_decreasing(error_series.p_zero_mean_l2) && ...
        is_monotone_decreasing(error_series.gradp_l2);
    all_success = all(cellfun(@(x) x.success, run_infos)) && ...
        all(cellfun(@(x) x.success, startup_infos));
    qv_above_floor = all(error_series.combined_qv_l2 > cfg.roundoff_floor);
    is_velocity_informative = all_success && qv_monotone && qv_above_floor;
    is_pressure_informative = all_success && pressure_monotone && ...
        all(error_series.p_zero_mean_l2 > cfg.roundoff_floor);

    report = struct();
    report.version = 2;
    report.experiment_name = 'temporal_convergence_smoke_v2';
    report.protocol = 'qv_primary_pressure_diagnostic';
    report.primary_metric = 'combined_qv_l2';
    report.startup_policy = char(cfg.opts.startup_policy);
    report.Nx = cfg.Nx;
    report.Ny = cfg.Ny;
    report.T = cfg.T;
    report.dt_list = cfg.dt_list;
    report.dt_ref = strategy.dt_ref;
    report.reference_quality = strategy.reference_quality;
    report.strategy = strategy;
    report.startup_info = startup_infos;
    report.startup_parameter_warning = first_nonempty_warning(startup_infos);
    report.run_info = run_infos;
    report.run_outputs = run_outputs;
    report.final_states = final_states;
    report.errors = error_series;
    report.error_by_level = error_by_level;
    report.orders = orders;
    report.primary_orders = struct('q', orders.q_l2, 'v', orders.v_l2, ...
        'combined_qv', orders.combined_qv_l2);
    report.pressure_notes = pressure_notes(orders, error_series);
    report.is_velocity_informative = is_velocity_informative;
    report.is_pressure_informative = is_pressure_informative;
    report.all_success = all_success;
    report.qv_errors_monotone = qv_monotone;
    report.pressure_errors_monotone = pressure_monotone;
    report.notes = make_notes(is_velocity_informative, orders);
end

function cfg = experiment_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'convergence_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'convergence_Ny', get_option(user_opts, 'Ny', 4));
    cfg.T = get_option(user_opts, 'convergence_T', 2.0e-5);
    cfg.dt_list = get_option(user_opts, 'convergence_dt_list', [1.0e-5, 5.0e-6, 2.5e-6]);
    cfg.dt_list = cfg.dt_list(:).';
    cfg.max_steps = get_option(user_opts, 'convergence_max_steps', 20);
    cfg.roundoff_floor = get_option(user_opts, 'convergence_roundoff_floor', 1.0e-13);
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'startup_policy', 'fft_first_order_startup'));
    cfg.opts = override_options(cfg.opts, user_opts);
    cfg.opts.startup_policy = get_option(cfg.opts, 'startup_policy', 'fft_first_order_startup');
    cfg.opts.convergence_dt_ref = get_option(user_opts, 'convergence_dt_ref', min(cfg.dt_list) / 2);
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

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function validate_config(cfg)
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_temporal_convergence_smoke_experiment_v2:GridTooLarge', ...
            'smoke convergence experiment is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.dt_list) < 3
        error('BE2_temporal_convergence_smoke_experiment_v2:NeedThreeDt', ...
            'dt_list must include at least three comparison steps.');
    end
    all_dt = [cfg.dt_list, cfg.opts.convergence_dt_ref];
    for k = 1:numel(all_dt)
        steps = round(cfg.T / all_dt(k));
        if steps < 1 || abs(steps * all_dt(k) - cfg.T) > 1.0e-12 * max(1, cfg.T)
            error('BE2_temporal_convergence_smoke_experiment_v2:BadDt', ...
                'each dt and dt_ref must divide T.');
        end
        if steps > cfg.max_steps
            error('BE2_temporal_convergence_smoke_experiment_v2:TooManySteps', ...
                'requested %d steps, max is %d.', steps, cfg.max_steps);
        end
    end
end

function [result, run_info] = startup_only_output(state, startup_info, params, T)
    result = struct('final_state', state, 'history', struct());
    run_info = struct();
    run_info.success = startup_info.success;
    run_info.num_steps = 0;
    run_info.target_num_steps = 0;
    run_info.T = T;
    run_info.dt = params.dt;
    run_info.max_div_after_projection = startup_info.div_after_projection;
    run_info.min_q_distance_to_lower = startup_info.q_margin.min_distance_to_lower;
    run_info.min_q_distance_to_upper = startup_info.q_margin.min_distance_to_upper;
    run_info.max_residual_reduction_ratio = startup_info.residual_reduction_ratio;
    run_info.max_abs_pressure_mean = abs(startup_info.pressure_mean);
    run_info.all_q_admissible = startup_info.q_admissible;
    run_info.reasons = {startup_info.reason};
    run_info.stopped_reason = 'startup_only';
end

function text = first_nonempty_warning(startup_infos)
    text = '';
    for k = 1:numel(startup_infos)
        if isstruct(startup_infos{k}) && isfield(startup_infos{k}, 'parameter_warning') && ...
                ~isempty(startup_infos{k}.parameter_warning)
            text = startup_infos{k}.parameter_warning;
            return;
        end
    end
end

function errors = init_error_series(n)
    fields = {'q_l2', 'v_l2', 'p_zero_mean_l2', 'gradp_l2', ...
        'q_linf', 'v_linf', 'p_zero_mean_linf', 'gradp_linf', ...
        'combined_qv_l2', 'combined_qv_linf', 'combined_with_pressure_l2'};
    errors = struct();
    for k = 1:numel(fields)
        errors.(fields{k}) = NaN(1, n);
    end
end

function errors = init_error_by_level(n)
    proto = struct('q_l2', NaN, 'v_l2', NaN, 'p_zero_mean_l2', NaN, ...
        'gradp_l2', NaN, 'q_linf', NaN, 'v_linf', NaN, ...
        'p_zero_mean_linf', NaN, 'gradp_linf', NaN, ...
        'combined_qv_l2', NaN, 'combined_qv_linf', NaN, ...
        'combined_with_pressure_l2', NaN, 'pressure_diagnostics', struct());
    errors = repmat(proto, n, 1);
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

function text = pressure_notes(orders, errors)
    low_order = isfield(orders, 'p_zero_mean_l2') && ...
        any(isfinite(orders.p_zero_mean_l2)) && min(orders.p_zero_mean_l2) < 1.5;
    large_pressure = max(errors.p_zero_mean_l2) > 1.0e3;
    if low_order || large_pressure
        text = ['pressure is diagnostic-only in this protocol; lower pressure ', ...
            'order or large pressure error does not by itself fail q/v convergence'];
    else
        text = 'pressure diagnostics are finite and separated from the primary q/v norm';
    end
end

function text = make_notes(is_velocity_informative, orders)
    if is_velocity_informative
        text = ['velocity-focused smoke convergence is informative; this is ', ...
            'not a production-grade second-order validation'];
    elseif isfield(orders, 'v_l2') && any(isfinite(orders.v_l2))
        text = ['velocity-focused smoke convergence ran but is not fully ', ...
            'informative; inspect q/v error monotonicity and roundoff'];
    else
        text = 'velocity-focused smoke convergence is not informative';
    end
end
