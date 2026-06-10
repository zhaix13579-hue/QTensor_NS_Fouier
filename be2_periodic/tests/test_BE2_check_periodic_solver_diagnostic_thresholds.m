function diag = test_BE2_check_periodic_solver_diagnostic_thresholds()
%TEST_BE2_CHECK_PERIODIC_SOLVER_DIAGNOSTIC_THRESHOLDS Round 38 thresholds.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 3, 'save_lightweight', false));
    [result, run_info] = BE2_run_periodic_case(opts);
    normal = BE2_check_periodic_solver_diagnostic_thresholds( ...
        result, run_info, opts);
    if ~normal.pass
        error('test_BE2_check_periodic_solver_diagnostic_thresholds:NormalFailed', ...
            'normal smoke should pass thresholds.');
    end

    high_div = run_info;
    high_div.max_div_after_projection = 2.0e-6;
    div_check = BE2_check_periodic_solver_diagnostic_thresholds( ...
        result, high_div, opts);
    if div_check.pass || ~has_reason(div_check.fail_reasons, ...
            'projection_threshold_exceeded')
        error('test_BE2_check_periodic_solver_diagnostic_thresholds:DivNotFailed', ...
            'high divergence should fail.');
    end

    closure_bad = run_info;
    closure_bad.closure_failure_count = 1;
    closure_check = BE2_check_periodic_solver_diagnostic_thresholds( ...
        result, closure_bad, opts);
    if closure_check.pass || ~has_reason(closure_check.fail_reasons, ...
            'closure_failure_detected')
        error('test_BE2_check_periodic_solver_diagnostic_thresholds:ClosureNotFailed', ...
            'closure failure should fail.');
    end

    pressure_result = result;
    for k = 1:numel(pressure_result.history)
        pressure_result.history(k).pressure_mean = 1.0;
    end
    pressure_check = BE2_check_periodic_solver_diagnostic_thresholds( ...
        pressure_result, run_info, opts);
    if ~pressure_check.pass || ~pressure_check.pressure_diagnostic_only || ...
            ~has_reason(pressure_check.warnings, 'pressure_mean_gauge_warning')
        error('test_BE2_check_periodic_solver_diagnostic_thresholds:PressurePolicy', ...
            'pressure mean should warn but not fail primary threshold check.');
    end

    diag = struct();
    diag.normal_pass = normal.pass;
    diag.high_div_pass = div_check.pass;
    diag.closure_bad_pass = closure_check.pass;
    diag.pressure_warning_count = numel(pressure_check.warnings);
    diag.pressure_diagnostic_only = pressure_check.pressure_diagnostic_only;
end

function tf = has_reason(reasons, target)
    tf = any(strcmp(string(reasons), string(target)));
end
