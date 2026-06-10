function check = BE2_check_periodic_solver_diagnostic_thresholds(result, run_info, opts)
%BE2_CHECK_PERIODIC_SOLVER_DIAGNOSTIC_THRESHOLDS Bounded smoke pass/warn policy.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    fail_reasons = {};
    warnings = {};

    if ~isstruct(run_info) || ~isfield(run_info, 'success') || ~run_info.success
        fail_reasons{end + 1} = 'solver_success_false'; %#ok<AGROW>
    end
    if get_field(run_info, 'max_div_after_projection', Inf) > ...
            opts.threshold_max_div_after_projection
        fail_reasons{end + 1} = 'projection_threshold_exceeded'; %#ok<AGROW>
    end
    if get_field(run_info, 'min_q_margin', -Inf) < opts.threshold_min_q_margin
        fail_reasons{end + 1} = 'q_margin_threshold_exceeded'; %#ok<AGROW>
    end
    if get_field(run_info, 'closure_failure_count', Inf) ~= 0
        fail_reasons{end + 1} = 'closure_failure_detected'; %#ok<AGROW>
    end
    if get_field(run_info, 'newton_failure_count', Inf) ~= 0
        fail_reasons{end + 1} = 'newton_failure_detected'; %#ok<AGROW>
    end
    if ~has_finite_final_state(result)
        fail_reasons{end + 1} = 'nonfinite_final_state'; %#ok<AGROW>
    end

    if get_field(run_info, 'max_closure_grad_norm', 0) > ...
            opts.warning_max_closure_grad_norm
        warnings{end + 1} = 'closure_grad_norm_warning'; %#ok<AGROW>
    end
    if get_field(run_info, 'max_closure_iter', 0) > opts.warning_max_closure_iter
        warnings{end + 1} = 'closure_iter_warning'; %#ok<AGROW>
    end
    if get_field(run_info, 'max_residual_reduction_ratio', 0) > ...
            opts.warning_max_residual_reduction_ratio
        warnings{end + 1} = 'residual_reduction_warning'; %#ok<AGROW>
    end
    pressure_mean = max_abs_history_field(get_field(result, 'history', []), ...
        'pressure_mean');
    if pressure_mean > opts.warning_pressure_mean
        warnings{end + 1} = 'pressure_mean_gauge_warning'; %#ok<AGROW>
    end

    check = struct();
    check.pass = isempty(fail_reasons);
    check.fail_reasons = fail_reasons(:);
    check.warnings = warnings(:);
    check.pressure_diagnostic_only = true;
    check.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    check.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    check.max_abs_pressure_mean = pressure_mean;
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function tf = has_finite_final_state(result)
    tf = isstruct(result) && isfield(result, 'final_state') && ...
        isstruct(result.final_state) && isfield(result.final_state, 'q_cur') && ...
        isfield(result.final_state, 'v_cur') && isfield(result.final_state, 'p_cur') && ...
        all(isfinite(result.final_state.q_cur(:))) && ...
        all(isfinite(result.final_state.v_cur(:))) && ...
        all(isfinite(result.final_state.p_cur(:)));
end

function value = max_abs_history_field(history, name)
    if isempty(history) || ~isstruct(history) || ~isfield(history, name)
        value = NaN;
        return;
    end
    values = [history.(name)];
    values = values(isfinite(values));
    if isempty(values)
        value = NaN;
    else
        value = max(abs(values));
    end
end
