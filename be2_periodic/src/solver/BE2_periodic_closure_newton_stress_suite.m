function stress = BE2_periodic_closure_newton_stress_suite(opts)
%BE2_PERIODIC_CLOSURE_NEWTON_STRESS_SUITE Run bounded solver stress cases.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    base_opts = BE2_make_periodic_solver_options(opts);
    base_opts.Nx = get_raw_value(opts, 'Nx', 4);
    base_opts.Ny = get_raw_value(opts, 'Ny', 4);
    base_opts.num_steps = get_raw_value(opts, 'num_steps', 2);
    base_opts.T = [];
    base_opts.save_lightweight = false;

    cases = default_cases();
    reports = repmat(empty_case_report(), numel(cases), 1);
    for k = 1:numel(cases)
        case_opts = base_opts;
        case_opts.initial_case = cases(k).initial_case;
        case_opts.num_steps = cases(k).num_steps;
        case_opts.T = [];
        if isfield(cases(k), 'newton_tol') && ~isempty(cases(k).newton_tol)
            case_opts.newton_tol = cases(k).newton_tol;
            case_opts.newton_abs_tol = cases(k).newton_abs_tol;
            case_opts.max_newton_iter = cases(k).max_newton_iter;
        end
        [result, run_info] = BE2_run_periodic_case(case_opts);
        check = BE2_check_periodic_solver_diagnostic_thresholds( ...
            result, run_info, case_opts);
        reports(k) = make_case_report(cases(k), result, run_info, check);
    end

    stress = struct();
    stress.cases = reports;
    stress.max_closure_iter = max_finite([reports.max_closure_iter]);
    stress.max_closure_grad_norm = max_finite([reports.max_closure_grad_norm]);
    stress.closure_reset_count = sum_finite([reports.closure_reset_count]);
    stress.closure_line_search_failure_count = ...
        sum_finite([reports.closure_line_search_failure_count]);
    stress.closure_failure_count = sum_finite([reports.closure_failure_count]);
    stress.newton_failure_count = sum_finite([reports.newton_failure_count]);
    stress.min_q_margin = min_finite([reports.min_q_margin]);
    stress.max_div_after_projection = max_finite([reports.max_div_after_projection]);
    stress.success_flags = [reports.success];
    stress.threshold_flags = [reports.threshold_pass];
    stress.conclusion = choose_conclusion(reports);
    stress.runtime_total = toc(t_total);
    stress.pressure_diagnostic_only = true;
    stress.production_validated = false;
end

function cases = default_cases()
    cases = repmat(struct('name', "", 'initial_case', "", 'num_steps', 2, ...
        'newton_tol', [], 'newton_abs_tol', [], 'max_newton_iter', []), 4, 1);
    cases(1).name = "stress_01_moderate_q_amplitude";
    cases(1).initial_case = "stress_01_moderate_q_amplitude";
    cases(2).name = "stress_02_near_boundary_but_admissible_q";
    cases(2).initial_case = "stress_02_near_boundary_but_admissible_q";
    cases(3).name = "stress_03_velocity_vortex_stronger";
    cases(3).initial_case = "stress_03_velocity_vortex_stronger";
    cases(4).name = "stress_04_mixed_qv_with_tighter_newton_tol";
    cases(4).initial_case = "case_03_mixed_qv_smooth";
    cases(4).num_steps = 3;
    cases(4).newton_tol = 1.0e-11;
    cases(4).newton_abs_tol = 1.0e-13;
    cases(4).max_newton_iter = 8;
end

function report = empty_case_report()
    report = struct('name', "", 'initial_case', "", 'success', false, ...
        'reason', "", 'threshold_pass', false, 'q_admissible', false, ...
        'max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
        'closure_reset_count', NaN, ...
        'closure_line_search_failure_count', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
        'min_q_margin', NaN, 'max_div_after_projection', NaN, ...
        'runtime_total', NaN, 'fail_reasons', {{}});
end

function report = make_case_report(c, result, run_info, check)
    summary = BE2_periodic_solver_summary(result.history);
    report = empty_case_report();
    report.name = c.name;
    report.initial_case = c.initial_case;
    report.success = logical(get_field(run_info, 'success', false));
    report.reason = string(get_field(run_info, 'reason', 'unknown'));
    report.threshold_pass = logical(get_field(check, 'pass', false));
    report.q_admissible = get_field(run_info, 'min_q_margin', -Inf) > 0;
    report.max_closure_iter = get_field(run_info, 'max_closure_iter', NaN);
    report.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', NaN);
    report.closure_reset_count = get_field(summary, 'closure_reset_count', NaN);
    report.closure_line_search_failure_count = get_field(summary, ...
        'closure_line_search_failure_count', NaN);
    report.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    report.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    report.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    report.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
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
    if all([reports.success]) && all([reports.threshold_pass]) && ...
            all([reports.q_admissible])
        conclusion = "bounded_stress_suite_passed";
    elseif any([reports.closure_failure_count] > 0) || ...
            any([reports.closure_line_search_failure_count] > 0)
        conclusion = "closure_near_failure_detected";
    elseif any([reports.newton_failure_count] > 0)
        conclusion = "newton_near_failure_detected";
    elseif ~all([reports.success]) || ~all([reports.threshold_pass]) || ...
            ~all([reports.q_admissible])
        conclusion = "stress_case_failed";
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
