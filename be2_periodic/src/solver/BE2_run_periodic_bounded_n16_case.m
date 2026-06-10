function case16 = BE2_run_periodic_bounded_n16_case(opts)
%BE2_RUN_PERIODIC_BOUNDED_N16_CASE Run a short n=16 bounded smoke case.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    runtime_limit = get_raw_value(raw, 'runtime_failure_threshold', Inf);
    raw.Nx = get_raw_value(raw, 'Nx', 16);
    raw.Ny = get_raw_value(raw, 'Ny', 16);
    raw.num_steps = get_raw_value(raw, 'num_steps', 4);
    raw.T = [];
    raw.initial_case = get_raw_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = get_raw_value(raw, 'save_lightweight', true);
    raw.output_stride = get_raw_value(raw, 'output_stride', 1);
    solver_opts = BE2_make_periodic_solver_options(raw);

    try
        [result, run_info] = BE2_run_periodic_case(solver_opts);
        threshold_check = BE2_check_periodic_solver_diagnostic_thresholds( ...
            result, run_info, solver_opts);
        finite_state = final_state_finite(result);
        reason = string(run_info.reason);
    catch err
        result = struct();
        run_info = failed_info(err, t_total);
        threshold_check = struct('pass', false, ...
            'fail_reasons', {{'run_error'}}, 'warnings', {{}}, ...
            'pressure_diagnostic_only', true);
        finite_state = false;
        reason = string(['run_error:' err.identifier]);
    end

    runtime_total = get_field(run_info, 'runtime_total', toc(t_total));
    too_slow = runtime_total > runtime_limit;
    conclusion = choose_conclusion(run_info, threshold_check, finite_state, ...
        too_slow);

    case16 = struct();
    case16.success = logical(get_field(run_info, 'success', false)) && ...
        threshold_check.pass && finite_state && ~too_slow;
    case16.reason = reason;
    case16.conclusion = conclusion;
    case16.Nx = solver_opts.Nx;
    case16.Ny = solver_opts.Ny;
    case16.num_steps = solver_opts.num_steps;
    case16.initial_case = solver_opts.initial_case;
    case16.num_steps_completed = get_field(run_info, ...
        'num_steps_completed', 0);
    case16.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    case16.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    case16.max_closure_iter = get_field(run_info, 'max_closure_iter', NaN);
    case16.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', NaN);
    case16.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    case16.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    case16.runtime_total = runtime_total;
    case16.threshold_check = threshold_check;
    case16.final_state_finite = finite_state;
    case16.pressure_diagnostic_only = true;
    if isfield(result, 'output_path')
        case16.output_path = result.output_path;
    else
        case16.output_path = "";
    end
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

function tf = final_state_finite(result)
    tf = isstruct(result) && isfield(result, 'final_state') && ...
        isfield(result.final_state, 'q_cur') && ...
        isfield(result.final_state, 'v_cur') && ...
        isfield(result.final_state, 'p_cur') && ...
        all(isfinite(result.final_state.q_cur(:))) && ...
        all(isfinite(result.final_state.v_cur(:))) && ...
        all(isfinite(result.final_state.p_cur(:)));
end

function info = failed_info(err, t_total)
    info = struct();
    info.success = false;
    info.reason = ['run_error:' err.identifier];
    info.num_steps_completed = 0;
    info.max_div_after_projection = NaN;
    info.min_q_margin = NaN;
    info.max_closure_iter = NaN;
    info.max_closure_grad_norm = NaN;
    info.closure_failure_count = NaN;
    info.newton_failure_count = NaN;
    info.runtime_total = toc(t_total);
end

function conclusion = choose_conclusion(run_info, check, finite_state, too_slow)
    reasons = string(check.fail_reasons);
    if get_field(run_info, 'closure_failure_count', 0) ~= 0 || ...
            any(strcmp(reasons, "closure_failure_detected"))
        conclusion = "closure_failure_detected";
    elseif get_field(run_info, 'newton_failure_count', 0) ~= 0 || ...
            any(strcmp(reasons, "newton_failure_detected"))
        conclusion = "newton_failure_detected";
    elseif any(strcmp(reasons, "projection_threshold_exceeded"))
        conclusion = "projection_threshold_exceeded";
    elseif any(strcmp(reasons, "q_margin_threshold_exceeded"))
        conclusion = "q_margin_threshold_exceeded";
    elseif too_slow
        conclusion = "runtime_too_high";
    elseif get_field(run_info, 'success', false) && check.pass && finite_state
        conclusion = "bounded_n16_smoke_passed";
    elseif ~get_field(run_info, 'success', false) || ~check.pass || ~finite_state
        conclusion = "bounded_n16_smoke_failed";
    else
        conclusion = "unresolved";
    end
end
