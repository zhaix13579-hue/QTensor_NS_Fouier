function sweep = BE2_periodic_compact_parameter_sweep(opts)
%BE2_PERIODIC_COMPACT_PARAMETER_SWEEP Run a small bounded parameter sweep.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    base_opts = BE2_make_periodic_solver_options(opts);
    base_opts.Nx = get_raw_value(opts, 'Nx', 4);
    base_opts.Ny = get_raw_value(opts, 'Ny', 4);
    base_opts.num_steps = get_raw_value(opts, 'num_steps', 3);
    base_opts.T = [];
    base_opts.initial_case = get_raw_value(opts, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    base_opts.save_lightweight = false;

    cases = default_cases(BE2_periodic_params_from_options(base_opts));
    reports = repmat(empty_case_report(), numel(cases), 1);
    for k = 1:numel(cases)
        case_opts = base_opts;
        case_opts.(cases(k).parameter_name) = cases(k).parameter_value;
        [result, run_info] = BE2_run_periodic_case(case_opts);
        check = BE2_check_periodic_solver_diagnostic_thresholds( ...
            result, run_info, case_opts);
        reports(k) = make_case_report(cases(k), run_info, check);
    end

    sweep = struct();
    sweep.cases = reports;
    sweep.success_flags = [reports.success];
    sweep.reasons = string({reports.reason});
    sweep.max_div_after_projection = max_finite([reports.max_div_after_projection]);
    sweep.min_q_margin = min_finite([reports.min_q_margin]);
    sweep.max_closure_iter = max_finite([reports.max_closure_iter]);
    sweep.max_closure_grad_norm = max_finite([reports.max_closure_grad_norm]);
    sweep.closure_failure_count = sum_finite([reports.closure_failure_count]);
    sweep.newton_failure_count = sum_finite([reports.newton_failure_count]);
    sweep.runtime_total = toc(t_total);
    sweep.conclusion = choose_conclusion(reports);
    sweep.pressure_diagnostic_only = true;
    sweep.production_validated = false;
end

function cases = default_cases(params)
    rows = { ...
        "baseline", "eta", params.eta, 1.0; ...
        "eta_half", "eta", 0.5 * params.eta, 0.5; ...
        "eta_double", "eta", 2.0 * params.eta, 2.0; ...
        "rho_s_half", "rho_s", 0.5 * params.rho_s, 0.5; ...
        "rho_s_double", "rho_s", 2.0 * params.rho_s, 2.0; ...
        "c_half", "c", 0.5 * params.c, 0.5; ...
        "c_one_point_five", "c", 1.5 * params.c, 1.5};
    cases = repmat(struct('name', "", 'parameter_name', "", ...
        'parameter_value', NaN, 'factor', NaN), size(rows, 1), 1);
    for k = 1:size(rows, 1)
        cases(k).name = rows{k, 1};
        cases(k).parameter_name = rows{k, 2};
        cases(k).parameter_value = rows{k, 3};
        cases(k).factor = rows{k, 4};
    end
end

function report = empty_case_report()
    report = struct('name', "", 'parameter_name', "", ...
        'parameter_value', NaN, 'factor', NaN, 'success', false, ...
        'reason', "", 'threshold_pass', false, ...
        'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
        'max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
        'runtime_total', NaN, 'fail_reasons', {{}});
end

function report = make_case_report(c, run_info, check)
    report = empty_case_report();
    report.name = c.name;
    report.parameter_name = c.parameter_name;
    report.parameter_value = c.parameter_value;
    report.factor = c.factor;
    report.success = logical(get_field(run_info, 'success', false));
    report.reason = string(get_field(run_info, 'reason', 'unknown'));
    report.threshold_pass = logical(get_field(check, 'pass', false));
    report.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    report.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    report.max_closure_iter = get_field(run_info, 'max_closure_iter', NaN);
    report.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', NaN);
    report.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    report.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    report.runtime_total = get_field(run_info, 'runtime_total', NaN);
    report.fail_reasons = check.fail_reasons;
end

function value = get_raw_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function conclusion = choose_conclusion(reports)
    reasons = {};
    for k = 1:numel(reports)
        reasons = [reasons; reports(k).fail_reasons(:)]; %#ok<AGROW>
    end
    reasons = string(reasons);
    if all([reports.success]) && all([reports.threshold_pass])
        conclusion = "compact_parameter_sweep_passed";
    elseif any(strcmp(reasons, "closure_failure_detected"))
        conclusion = "closure_failure_detected";
    elseif any(strcmp(reasons, "newton_failure_detected"))
        conclusion = "newton_failure_detected";
    elseif any(strcmp(reasons, "projection_threshold_exceeded"))
        conclusion = "projection_threshold_exceeded";
    elseif any(strcmp(reasons, "q_margin_threshold_exceeded"))
        conclusion = "q_margin_threshold_exceeded";
    elseif ~all([reports.success]) || ~all([reports.threshold_pass])
        conclusion = "some_parameter_cases_failed";
    else
        conclusion = "unresolved";
    end
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = max(x); end
end

function value = min_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = min(x); end
end

function value = sum_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = 0; else, value = sum(x); end
end
