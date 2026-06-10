function report = BE2_temporal_convergence_smoke_experiment(opts)
%BE2_TEMPORAL_CONVERGENCE_SMOKE_EXPERIMENT Small deterministic time study.
%   The finest time step is used as the reference.  This smoke experiment is
%   intended to expose diagnostics, not to claim production accuracy.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end

    cfg = experiment_config(opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, 2*pi, 2*pi);
    nlev = numel(cfg.dt_list);
    results = cell(nlev, 1);
    run_infos = cell(nlev, 1);
    final_states = cell(nlev, 1);

    for k = 1:nlev
        params = make_params(cfg.dt_list(k));
        run_opts = cfg.opts;
        run_opts.convergence_T = cfg.T;
        run_opts.convergence_max_steps = cfg.max_steps;
        state0 = BE2_make_convergence_initial_state(ops, params, run_opts);
        [results{k}, run_infos{k}] = BE2_run_short_newton_smoke_trajectory( ...
            state0, ops, params, run_opts);
        final_states{k} = results{k}.final_state;
    end

    ref = final_states{end};
    error_series = init_error_series(nlev - 1);
    error_by_level = init_error_by_level(nlev - 1);
    for k = 1:nlev - 1
        err = BE2_compute_state_error_norms(final_states{k}, ref, ops, ...
            make_params(cfg.dt_list(k)), cfg.opts);
        error_by_level(k) = err;
        error_series = set_error_series(error_series, err, k);
    end

    orders = BE2_estimate_temporal_order(error_series, cfg.dt_list);
    all_success = all(cellfun(@(x) x.success, run_infos));
    monotone = error_series.combined_l2(end) <= ...
        error_series.combined_l2(1) * (1 + 1.0e-8);
    roundoff_floor = cfg.roundoff_floor;
    is_informative = all_success && monotone && ...
        all(error_series.combined_l2 > roundoff_floor);

    report = struct();
    report.version = 1;
    report.experiment_name = 'temporal_convergence_smoke_v1';
    report.Nx = cfg.Nx;
    report.Ny = cfg.Ny;
    report.T = cfg.T;
    report.dt_list = cfg.dt_list;
    report.reference_index = nlev;
    report.results = results;
    report.run_info = run_infos;
    report.errors = error_by_level;
    report.error_series = error_series;
    report.orders = orders;
    report.all_success = all_success;
    report.errors_monotone = monotone;
    report.is_informative = is_informative;
    report.notes = make_notes(is_informative, monotone, error_series, roundoff_floor);
end

function cfg = experiment_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'convergence_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'convergence_Ny', get_option(user_opts, 'Ny', 4));
    cfg.T = get_option(user_opts, 'convergence_T', 2.0e-5);
    cfg.dt_list = get_option(user_opts, 'convergence_dt_list', [1.0e-5, 5.0e-6, 2.5e-6]);
    cfg.dt_list = cfg.dt_list(:).';
    cfg.max_steps = get_option(user_opts, 'convergence_max_steps', 12);
    cfg.roundoff_floor = get_option(user_opts, 'convergence_roundoff_floor', 1.0e-12);
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3));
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

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function validate_config(cfg)
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_temporal_convergence_smoke_experiment:GridTooLarge', ...
            'smoke convergence experiment is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.dt_list) < 3
        error('BE2_temporal_convergence_smoke_experiment:NeedThreeDt', ...
            'dt_list must include at least dt, dt/2, and dt/4.');
    end
    for k = 1:numel(cfg.dt_list)
        steps = round(cfg.T / cfg.dt_list(k));
        if steps < 1 || abs(steps * cfg.dt_list(k) - cfg.T) > 1.0e-12 * max(1, cfg.T)
            error('BE2_temporal_convergence_smoke_experiment:BadDt', ...
                'each dt must divide T.');
        end
        if steps > cfg.max_steps
            error('BE2_temporal_convergence_smoke_experiment:TooManySteps', ...
                'requested %d steps, max is %d.', steps, cfg.max_steps);
        end
    end
end

function errors = init_error_series(n)
    fields = {'q_l2', 'v_l2', 'p_l2', 'q_linf', 'v_linf', 'p_linf', 'combined_l2'};
    errors = struct();
    for k = 1:numel(fields)
        errors.(fields{k}) = NaN(1, n);
    end
end

function errors = init_error_by_level(n)
    proto = struct('q_l2', NaN, 'v_l2', NaN, 'p_l2', NaN, ...
        'q_linf', NaN, 'v_linf', NaN, 'p_linf', NaN, ...
        'combined_l2', NaN);
    errors = repmat(proto, n, 1);
end

function errors = set_error_series(errors, err, idx)
    fields = fieldnames(errors);
    for k = 1:numel(fields)
        errors.(fields{k})(idx) = err.(fields{k});
    end
end

function notes = make_notes(is_informative, monotone, errors, floor_value)
    if is_informative
        notes = 'informative smoke convergence diagnostics; not a production accuracy claim';
    elseif ~monotone
        notes = 'not informative: error did not decrease monotonically against finest reference';
    elseif any(errors.combined_l2 <= floor_value)
        notes = 'not informative: errors are near the configured roundoff floor';
    else
        notes = 'not informative: one or more short smoke runs failed';
    end
end
