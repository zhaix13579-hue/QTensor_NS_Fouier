function report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts)
%BE2_COMPLETE_SCHEME_FULL_PARAMETER_STARTUP_L2_EXPERIMENT Round 34 L2 smoke.
%   Complete-scheme, experiment-only L2 verification with matched
%   full-parameter startup.  This is not a production trajectory runner.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = experiment_config(opts);
    family = BE2_l2_verification_case_family(case_family_opts(cfg, opts));
    family = select_cases(family, cfg.case_names);
    ncase = numel(family);

    complete_cases = repmat(empty_case_report(), 1, ncase);
    exact_cases = repmat(empty_case_report(), 1, ncase);
    acceptances = cell(1, ncase);
    for c = 1:ncase
        complete_cases(c) = run_order_series(family(c), cfg, ...
            'matched_full_parameter_startup');
        exact_cases(c) = run_order_series(family(c), cfg, 'exact_history');
        acceptances{c} = BE2_l2_order_acceptance_check(complete_cases(c), ...
            cfg.accept_opts);
    end

    primary_idx = min(max(1, cfg.primary_case_index), ncase);
    primary = complete_cases(primary_idx);
    exact_primary = exact_cases(primary_idx);
    all_primary_pass = true;
    for c = 1:ncase
        all_primary_pass = all_primary_pass && acceptances{c}.primary_L2_pass;
    end

    report = primary;
    report.experiment_name = 'complete_scheme_full_parameter_startup_L2_experiment';
    report.experiment_only = true;
    report.protocol = 'L2-only full BE2 manufactured verification';
    report.startup_mode = 'matched_full_parameter_startup';
    report.startup_policy = 'full_parameter_first_order_startup';
    report.body_scheme_control_mode = 'exact_history';
    report.primary_metrics = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2'};
    report.pressure_diagnostic_metrics = {'p_zero_mean_l2', 'gradp_l2'};
    report.case_family = family;
    report.complete_scheme_cases = complete_cases;
    report.exact_history_body_scheme_cases = exact_cases;
    report.primary_case_index = primary_idx;
    report.primary_case_name = primary.case_name;
    report.exact_history_control = exact_primary;
    report.acceptance = acceptances{primary_idx};
    report.acceptances = acceptances;
    report.all_complete_cases_primary_L2_pass = all_primary_pass;
    report.pressure_diagnostic_only = true;
    report.unforced_short_cauchy_policy = ['diagnostic only; not used as the ', ...
        'primary L2 second-order verification criterion'];
    report.conclusion = choose_conclusion(report, all_primary_pass);
    report.notes = make_notes(report);
end

function cfg = experiment_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'l2_verification_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'l2_verification_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.Lx = get_option(user_opts, 'Lx', 2*pi);
    cfg.Ly = get_option(user_opts, 'Ly', 2*pi);
    cfg.T = get_option(user_opts, 'l2_verification_T', get_option(user_opts, 'T', 2.0e-3));
    cfg.t0 = get_option(user_opts, 'l2_verification_t0', get_option(user_opts, 't0', 0.0));
    cfg.ntime_list = get_option(user_opts, 'l2_ntime_list', ...
        get_option(user_opts, 'ntime_list', [2, 4, 8]));
    cfg.ntime_list = cfg.ntime_list(:).';
    cfg.case_names = get_option(user_opts, 'l2_case_names', {});
    cfg.primary_case_index = get_option(user_opts, 'l2_primary_case_index', 3);
    cfg.accept_opts = struct('primary_order_lower_bound', ...
        get_option(user_opts, 'primary_order_lower_bound', 1.85), ...
        'primary_order_upper_bound', get_option(user_opts, ...
        'primary_order_upper_bound', 2.15), ...
        'l2_divergence_tolerance', get_option(user_opts, ...
        'l2_divergence_tolerance', 1.0e-6));
    cfg.base_opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-11, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-13, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'full_continuous_forced_initial_guess_policy', 'exact_perturbed', ...
        'full_continuous_forced_initial_perturbation', 1.0e-7));
    cfg.base_opts = override_options(cfg.base_opts, user_opts);
    validate_config(cfg);
end

function validate_config(cfg)
    if cfg.Nx < 4 || cfg.Ny < 4
        error('BE2_complete_scheme_full_parameter_startup_L2_experiment:GridTooSmall', ...
            'Nx and Ny must be at least 4.');
    end
    if numel(cfg.ntime_list) < 3 || any(cfg.ntime_list < 2) || any(cfg.ntime_list > 32)
        error('BE2_complete_scheme_full_parameter_startup_L2_experiment:BadNtimeList', ...
            'ntime_list must include at least three values in [2,32].');
    end
    if any(diff(cfg.ntime_list) <= 0)
        error('BE2_complete_scheme_full_parameter_startup_L2_experiment:UnsortedNtime', ...
            'ntime_list must be strictly increasing.');
    end
end

function opts = case_family_opts(cfg, user_opts)
    opts = cfg.base_opts;
    opts.l2_case_Nx = cfg.Nx;
    opts.l2_case_Ny = cfg.Ny;
    opts.Lx = cfg.Lx;
    opts.Ly = cfg.Ly;
    opts.l2_case_t0 = cfg.t0;
    opts = override_options(opts, user_opts);
end

function cases = select_cases(cases, names)
    if isempty(names)
        return;
    end
    if ischar(names) || isstring(names)
        names = cellstr(names);
    end
    keep = false(size(cases));
    for k = 1:numel(cases)
        keep(k) = any(strcmp(cases(k).name, names));
    end
    cases = cases(keep);
    if isempty(cases)
        error('BE2_complete_scheme_full_parameter_startup_L2_experiment:NoCasesSelected', ...
            'l2_case_names did not match any verification case.');
    end
end

function series = run_order_series(case_def, cfg, startup_mode)
    n = numel(cfg.ntime_list);
    errors = init_errors(n);
    runs = cell(1, n);
    solver_success = false(1, n);
    q_distance = NaN(1, n);
    div_after = NaN(1, n);
    qbar_count = NaN(1, n);
    forcing_count = NaN(1, n);
    residual_ratio = NaN(1, n);

    for k = 1:n
        run_opts = cfg.base_opts;
        run_opts.l2_verification_Nx = cfg.Nx;
        run_opts.l2_verification_Ny = cfg.Ny;
        run_opts.Lx = cfg.Lx;
        run_opts.Ly = cfg.Ly;
        run_opts.l2_verification_T = cfg.T;
        run_opts.l2_verification_t0 = cfg.t0;
        run_opts.l2_verification_ntime = cfg.ntime_list(k);
        run_opts.l2_startup_mode = startup_mode;
        runs{k} = BE2_run_full_forced_L2_verification_case(case_def, run_opts);
        errors = set_errors(errors, runs{k}.errors, k);
        solver_success(k) = runs{k}.solver_success;
        q_distance(k) = runs{k}.q_margin.min_distance_to_lower;
        div_after(k) = runs{k}.max_div_after_projection;
        qbar_count(k) = runs{k}.max_qbar_projection_count;
        forcing_count(k) = runs{k}.max_forcing_projection_count;
        residual_ratio(k) = runs{k}.max_residual_reduction_ratio;
    end

    dt_list = cfg.T ./ cfg.ntime_list;
    orders = BE2_estimate_temporal_order(errors, dt_list);
    series = empty_case_report();
    series.experiment_name = 'L2_order_series';
    series.experiment_only = true;
    series.case_name = case_def.name;
    series.case = case_def;
    series.Nx = cfg.Nx;
    series.Ny = cfg.Ny;
    series.T = cfg.T;
    series.t0 = cfg.t0;
    series.ntime_list = cfg.ntime_list;
    series.dt_list = dt_list;
    series.startup_mode = startup_mode;
    series.startup_policy = startup_policy_for_mode(startup_mode);
    series.runs = runs;
    series.errors = errors;
    series.orders = orders;
    series.q_l2_errors = errors.q_l2;
    series.v_l2_errors = errors.v_l2;
    series.vtilde_l2_errors = errors.vtilde_l2;
    series.combined_qv_l2_errors = errors.combined_qv_l2;
    series.p_zero_mean_l2_errors = errors.p_zero_mean_l2;
    series.gradp_l2_errors = errors.gradp_l2;
    series.q_l2_orders = get_order(orders, 'q_l2');
    series.v_l2_orders = get_order(orders, 'v_l2');
    series.vtilde_l2_orders = get_order(orders, 'vtilde_l2');
    series.combined_qv_l2_orders = get_order(orders, 'combined_qv_l2');
    series.p_zero_mean_l2_orders = get_order(orders, 'p_zero_mean_l2');
    series.gradp_l2_orders = get_order(orders, 'gradp_l2');
    series.solver_success = solver_success;
    series.q_admissible = all(q_distance > 0);
    series.q_margin_summary = struct('min_distance_to_lower', min(q_distance), ...
        'per_dt_distance_to_lower', q_distance);
    series.divergence_summary = struct('max_div_after_projection', max(div_after), ...
        'per_dt_max_div_after_projection', div_after);
    series.projection_summary = struct('max_qbar_projection_count', max(qbar_count), ...
        'max_forcing_projection_count', max(forcing_count), ...
        'per_dt_qbar_projection_count', qbar_count, ...
        'per_dt_forcing_projection_count', forcing_count);
    series.max_qbar_projection_count = max(qbar_count);
    series.max_forcing_projection_count = max(forcing_count);
    series.max_div_after_projection = max(div_after);
    series.max_residual_reduction_ratio = max(residual_ratio);
    series.pressure_diagnostic_only = true;
    series.no_production_claim = true;
end

function report = empty_case_report()
    report = struct();
    report.experiment_name = '';
    report.experiment_only = true;
    report.case_name = '';
    report.case = struct();
    report.Nx = NaN;
    report.Ny = NaN;
    report.T = NaN;
    report.t0 = NaN;
    report.ntime_list = [];
    report.dt_list = [];
    report.startup_mode = '';
    report.startup_policy = '';
    report.runs = {};
    report.errors = struct();
    report.orders = struct();
    report.q_l2_errors = [];
    report.v_l2_errors = [];
    report.vtilde_l2_errors = [];
    report.combined_qv_l2_errors = [];
    report.p_zero_mean_l2_errors = [];
    report.gradp_l2_errors = [];
    report.q_l2_orders = [];
    report.v_l2_orders = [];
    report.vtilde_l2_orders = [];
    report.combined_qv_l2_orders = [];
    report.p_zero_mean_l2_orders = [];
    report.gradp_l2_orders = [];
    report.solver_success = [];
    report.q_admissible = false;
    report.q_margin_summary = struct();
    report.divergence_summary = struct();
    report.projection_summary = struct();
    report.max_qbar_projection_count = NaN;
    report.max_forcing_projection_count = NaN;
    report.max_div_after_projection = NaN;
    report.max_residual_reduction_ratio = NaN;
    report.pressure_diagnostic_only = true;
    report.no_production_claim = true;
end

function errors = init_errors(n)
    names = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'gradp_l2', 'div_v_l2'};
    errors = struct();
    for k = 1:numel(names)
        errors.(names{k}) = NaN(1, n);
    end
end

function errors = set_errors(errors, err, idx)
    names = fieldnames(errors);
    for k = 1:numel(names)
        if isfield(err, names{k}) && isnumeric(err.(names{k}))
            errors.(names{k})(idx) = err.(names{k});
        end
    end
end

function conclusion = choose_conclusion(report, all_primary_pass)
    exact_accept = BE2_l2_order_acceptance_check(report.exact_history_control, ...
        struct('primary_order_lower_bound', 1.85, 'primary_order_upper_bound', 2.15));
    if report.acceptance.primary_L2_pass && exact_accept.primary_L2_pass && all_primary_pass
        conclusion = 'complete_scheme_startup_L2_second_order_verified';
    elseif exact_accept.primary_L2_pass && ~report.acceptance.primary_L2_pass
        conclusion = 'body_scheme_L2_second_order_but_complete_startup_unresolved';
    elseif ~all(report.solver_success)
        conclusion = 'solver_or_diagnostics_failed';
    else
        conclusion = 'L2_second_order_unresolved';
    end
end

function text = make_notes(report)
    switch report.conclusion
        case 'complete_scheme_startup_L2_second_order_verified'
            text = ['q/v/combined L2 pass the controlled full BE2 manufactured ', ...
                'verification with matched full-parameter startup'];
        case 'body_scheme_L2_second_order_but_complete_startup_unresolved'
            text = ['exact-history body scheme passes but complete startup ', ...
                'verification needs startup-to-step2 handoff inspection'];
        otherwise
            text = ['Round 34 L2 verification completed with conclusion = ', ...
                report.conclusion];
    end
end

function policy = startup_policy_for_mode(mode)
    if strcmp(mode, 'matched_full_parameter_startup')
        policy = 'full_parameter_first_order_startup';
    else
        policy = 'exact_history_control';
    end
end

function value = get_order(orders, name)
    value = NaN;
    if isstruct(orders) && isfield(orders, name)
        value = orders.(name);
    end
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
