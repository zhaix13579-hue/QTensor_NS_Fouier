function report = BE2_ntime_doubling_self_convergence_experiment(opts)
%BE2_NTIME_DOUBLING_SELF_CONVERGENCE_EXPERIMENT Reference-free Cauchy test.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = experiment_config(opts);
    n = numel(cfg.ntime_list);
    results = cell(n, 1);
    run_infos = cell(n, 1);
    solver_success = false(1, n);
    solver_iterations = NaN(1, n);
    q_margin_min = NaN(1, n);
    div_after = NaN(1, n);

    for k = 1:n
        case_opts = cfg.opts;
        case_opts.Nx = cfg.Nx;
        case_opts.Ny = cfg.Ny;
        case_opts.T = cfg.T;
        case_opts.ntime_Nx = cfg.Nx;
        case_opts.ntime_Ny = cfg.Ny;
        case_opts.ntime_T = cfg.T;
        case_opts.ntime_max_steps = max(cfg.ntime_list(k), cfg.max_steps);
        [result, info] = BE2_run_ntime_doubling_case(cfg.ntime_list(k), case_opts);
        result.run_info = info;
        results{k} = result;
        run_infos{k} = info;
        solver_success(k) = info.success;
        solver_iterations(k) = get_info_field(info, 'solver_iterations', NaN);
        q_margin_min(k) = get_info_field(info, 'q_margin_min', NaN);
        div_after(k) = get_info_field(info, 'max_div_after_projection', NaN);
    end

    diffs = BE2_compute_adjacent_ntime_differences(results, cfg.opts);
    orders = BE2_estimate_orders_from_adjacent_differences(diffs, cfg.ntime_list, cfg.opts);
    spatial_check = optional_spatial_check(cfg);

    report = struct();
    report.experiment_name = 'ntime_doubling_self_convergence';
    report.experiment_only = true;
    report.Nx = cfg.Nx;
    report.Ny = cfg.Ny;
    report.T = cfg.T;
    report.ntime_list = cfg.ntime_list;
    report.dt_list = cfg.T ./ cfg.ntime_list;
    report.startup_policy = char(cfg.opts.startup_policy);
    report.primary_metrics = cfg.primary_metrics;
    report.results = results;
    report.run_info = run_infos;
    report.diffs = diffs;
    report.orders = orders;
    report.q_margin_min = min(q_margin_min);
    report.q_margin_min_by_ntime = q_margin_min;
    report.max_div_after_projection = max(div_after);
    report.div_after_projection_by_ntime = div_after;
    report.solver_success = solver_success;
    report.solver_iterations = solver_iterations;
    report.reference_free = true;
    report.spatial_check = spatial_check;
    report.conclusion = choose_conclusion(report);
    report.notes = make_notes(report);
end

function cfg = experiment_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'ntime_Nx', get_option(user_opts, 'Nx', 31));
    cfg.Ny = get_option(user_opts, 'ntime_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.T = get_option(user_opts, 'ntime_T', get_option(user_opts, 'T', 2.0e-3));
    cfg.ntime_list = get_option(user_opts, 'ntime_list', ...
        [2, 4, 8, 16, 32, 64, 128, 256, 512]);
    cfg.ntime_list = cfg.ntime_list(:).';
    cfg.max_steps = get_option(user_opts, 'ntime_max_steps', max(cfg.ntime_list));
    cfg.primary_metrics = get_option(user_opts, 'primary_metrics', ...
        ["q_l2", "v_l2", "vtilde_l2", "combined_qv_l2"]);
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'startup_policy', 'fft_first_order_startup', ...
        'run_spatial_check', false));
    cfg.opts = override_options(cfg.opts, user_opts);
    cfg.opts.startup_policy = get_option(cfg.opts, 'startup_policy', 'fft_first_order_startup');
    validate_config(cfg);
end

function validate_config(cfg)
    if numel(cfg.ntime_list) < 3 || any(cfg.ntime_list <= 0) || ...
            any(cfg.ntime_list ~= round(cfg.ntime_list))
        error('BE2_ntime_doubling_self_convergence_experiment:BadNtimeList', ...
            'ntime_list must contain at least three positive integers.');
    end
    if any(diff(cfg.ntime_list) <= 0)
        error('BE2_ntime_doubling_self_convergence_experiment:UnsortedNtimeList', ...
            'ntime_list must be increasing.');
    end
end

function spatial = optional_spatial_check(cfg)
    if isfield(cfg.opts, 'run_spatial_check') && cfg.opts.run_spatial_check
        spatial = BE2_spatial_contamination_check(cfg.opts);
    else
        spatial = struct('status', 'not_run', ...
            'spatial_contamination_conclusion', 'unresolved', ...
            'reason', 'run_spatial_check option is false');
    end
end

function conclusion = choose_conclusion(report)
    if ~all(report.solver_success)
        conclusion = 'solver_tolerance_contamination_suspected';
        return;
    end
    if strcmp(report.spatial_check.spatial_contamination_conclusion, 'space_error_visible_at_n31')
        conclusion = 'space_error_contamination_suspected';
        return;
    end
    q_order = last_finite(report.orders.q_l2);
    v_order = last_finite(report.orders.v_l2);
    qv_order = last_finite(report.orders.combined_qv_l2);
    if isempty(report.orders.warnings) && all(isfinite([q_order, v_order, qv_order])) && ...
            min([q_order, v_order, qv_order]) > 1.7
        conclusion = 'qv_appears_second_order_in_self_convergence';
    elseif all(isfinite([v_order, qv_order])) && min([v_order, qv_order]) < 1.7
        conclusion = 'velocity_below_second_order_in_self_convergence';
    elseif ~isempty(report.orders.warnings)
        conclusion = 'non_informative_roundoff_or_nonmonotone';
    else
        conclusion = 'unresolved';
    end
end

function text = make_notes(report)
    if strcmp(report.conclusion, 'qv_appears_second_order_in_self_convergence')
        text = 'ntime-doubling self-convergence shows a promising q/v trend; not production-grade validation';
    elseif strcmp(report.conclusion, 'non_informative_roundoff_or_nonmonotone')
        text = 'self-convergence differences are roundoff-limited or nonmonotone; inspect all E_N values';
    else
        text = ['ntime-doubling self-convergence completed; conclusion = ', ...
            report.conclusion];
    end
end

function out = override_options(out, user_opts)
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
end

function value = get_info_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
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
