function matrix = BE2_periodic_stress_matrix_validation(opts)
%BE2_PERIODIC_STRESS_MATRIX_VALIDATION Run bounded representative cases.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    base = opts;
    base.Nx = get_raw_value(base, 'Nx', 4);
    base.Ny = get_raw_value(base, 'Ny', 4);
    base.num_steps = get_raw_value(base, 'num_steps', 3);
    base.runtime_cap_seconds = get_raw_value(base, 'runtime_cap_seconds', 120);
    base.save_lightweight = get_raw_value(base, 'save_lightweight', false);
    base.output_stride = get_raw_value(base, 'output_stride', 1);
    cases = default_cases(BE2_default_params(struct()));
    reports = repmat(empty_case_report(), numel(cases), 1);
    for k = 1:numel(cases)
        case_opts = base;
        case_opts.initial_case = cases(k).initial_case;
        if cases(k).eta_factor ~= 1
            case_opts.eta = cases(k).eta_factor;
        end
        if cases(k).rho_s_factor ~= 1
            case_opts.rho_s = cases(k).rho_s_factor;
        end
        if cases(k).c_factor ~= 1
            case_opts.c = cases(k).c_factor;
        end
        if cases(k).tighter_newton
            case_opts.newton_tol = 1.0e-11;
            case_opts.newton_abs_tol = 1.0e-13;
            case_opts.max_newton_iter = 8;
        end
        run = BE2_run_periodic_capped_long_smoke(case_opts);
        reports(k) = make_case_report(cases(k), run);
    end
    matrix = struct();
    matrix.case_table = reports;
    matrix.success_flags = [reports.success];
    matrix.reasons = string({reports.reason});
    matrix.max_div_after_projection = max_finite([reports.max_div_after_projection]);
    matrix.min_q_margin = min_finite([reports.min_q_margin]);
    matrix.max_closure_iter = max_finite([reports.max_closure_iter]);
    matrix.max_closure_grad_norm = max_finite([reports.max_closure_grad_norm]);
    matrix.closure_reset_count = sum_finite([reports.closure_reset_count]);
    matrix.closure_line_search_failure_count = ...
        sum_finite([reports.closure_line_search_failure_count]);
    matrix.closure_failure_count = sum_finite([reports.closure_failure_count]);
    matrix.newton_failure_count = sum_finite([reports.newton_failure_count]);
    matrix.runtime_total = toc(t_total);
    matrix.conclusion = choose_conclusion(reports);
    matrix.pressure_diagnostic_only = true;
    matrix.production_validated = false;
end

function cases = default_cases(params)
    rows = { ...
        "case_01", "baseline_mixed", "default", "default", ...
            "case_03_mixed_qv_smooth", 1, 1, 1, false; ...
        "case_02", "near_boundary_admissible_q", "default", "default", ...
            "stress_02_near_boundary_but_admissible_q", 1, 1, 1, false; ...
        "case_03", "stronger_velocity_vortex", "default", "default", ...
            "stress_03_velocity_vortex_stronger", 1, 1, 1, false; ...
        "case_04", "baseline_mixed", "eta_half", "default", ...
            "case_03_mixed_qv_smooth", 0.5 * params.eta, 1, 1, false; ...
        "case_05", "baseline_mixed", "rho_s_half", "default", ...
            "case_03_mixed_qv_smooth", 1, 0.5 * params.rho_s, 1, false; ...
        "case_06", "baseline_mixed", "c_one_point_five", "default", ...
            "case_03_mixed_qv_smooth", 1, 1, 1.5 * params.c, false; ...
        "case_07", "near_boundary_admissible_q", "default", "tighter", ...
            "stress_02_near_boundary_but_admissible_q", 1, 1, 1, true; ...
        "case_08", "stronger_velocity_vortex", "c_one_point_five", ...
            "default", "stress_03_velocity_vortex_stronger", 1, 1, ...
            1.5 * params.c, false};
    cases = repmat(struct('case_name', "", 'initial_condition', "", ...
        'parameter_regime', "", 'newton_tolerance', "", ...
        'initial_case', "", 'eta_factor', 1, 'rho_s_factor', 1, ...
        'c_factor', 1, 'tighter_newton', false), size(rows, 1), 1);
    for k = 1:size(rows, 1)
        cases(k).case_name = rows{k, 1};
        cases(k).initial_condition = rows{k, 2};
        cases(k).parameter_regime = rows{k, 3};
        cases(k).newton_tolerance = rows{k, 4};
        cases(k).initial_case = rows{k, 5};
        cases(k).eta_factor = rows{k, 6};
        cases(k).rho_s_factor = rows{k, 7};
        cases(k).c_factor = rows{k, 8};
        cases(k).tighter_newton = rows{k, 9};
    end
end

function report = empty_case_report()
    report = struct('case_name', "", 'initial_condition', "", ...
        'parameter_regime', "", 'newton_tolerance', "", ...
        'success', false, 'reason', "", 'conclusion', "", ...
        'num_steps_completed', NaN, 'max_div_after_projection', NaN, ...
        'min_q_margin', NaN, 'max_closure_iter', NaN, ...
        'max_closure_grad_norm', NaN, 'closure_reset_count', NaN, ...
        'closure_line_search_failure_count', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
        'runtime_total', NaN);
end

function report = make_case_report(c, run)
    report = empty_case_report();
    report.case_name = c.case_name;
    report.initial_condition = c.initial_condition;
    report.parameter_regime = c.parameter_regime;
    report.newton_tolerance = c.newton_tolerance;
    report.success = logical(run.success);
    report.reason = string(run.reason);
    report.conclusion = string(run.conclusion);
    report.num_steps_completed = run.num_steps_completed;
    report.max_div_after_projection = run.max_div_after_projection;
    report.min_q_margin = run.min_q_margin;
    report.max_closure_iter = run.max_closure_iter;
    report.max_closure_grad_norm = run.max_closure_grad_norm;
    report.closure_reset_count = run.diagnostics.closure_reset_count;
    report.closure_line_search_failure_count = ...
        run.diagnostics.closure_line_search_failure_count;
    report.closure_failure_count = run.closure_failure_count;
    report.newton_failure_count = run.newton_failure_count;
    report.runtime_total = run.runtime_total;
end

function conclusion = choose_conclusion(reports)
    conclusions = string({reports.conclusion});
    if any(strcmp(conclusions, "runtime_cap_reached"))
        conclusion = "runtime_cap_reached";
    elseif any([reports.closure_failure_count] > 0)
        conclusion = "closure_failure_detected";
    elseif any([reports.newton_failure_count] > 0)
        conclusion = "newton_failure_detected";
    elseif any(strcmp(conclusions, "projection_threshold_exceeded"))
        conclusion = "projection_threshold_exceeded";
    elseif any(strcmp(conclusions, "q_margin_threshold_exceeded"))
        conclusion = "q_margin_threshold_exceeded";
    elseif all([reports.success])
        conclusion = "bounded_stress_matrix_passed";
    elseif ~all([reports.success])
        conclusion = "some_stress_cases_failed";
    else
        conclusion = "unresolved";
    end
end

function value = get_raw_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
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
