function case32 = BE2_run_periodic_bounded_n32_manual_case(opts)
%BE2_RUN_PERIODIC_BOUNDED_N32_MANUAL_CASE Manual bounded n=32 smoke case.
%   This helper is intended for explicit manual use only.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    runtime_cap = get_raw_value(raw, 'runtime_cap_seconds', Inf);
    raw.Nx = get_raw_value(raw, 'Nx', 32);
    raw.Ny = get_raw_value(raw, 'Ny', 32);
    raw.num_steps = get_raw_value(raw, 'num_steps', 2);
    raw.T = [];
    raw.initial_case = get_raw_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = get_raw_value(raw, 'save_lightweight', true);
    raw.output_stride = get_raw_value(raw, 'output_stride', 1);
    opts32 = BE2_make_periodic_solver_options(raw);

    try
        [result, run_info] = BE2_run_periodic_case(opts32);
        check = BE2_check_periodic_solver_diagnostic_thresholds( ...
            result, run_info, opts32);
        runtime_total = get_field(run_info, 'runtime_total', toc(t_total));
        runtime_ok = runtime_total <= runtime_cap;
        success = run_info.success && check.pass && runtime_ok;
        if success
            conclusion = "bounded_n32_manual_smoke_passed";
            reason = string(run_info.reason);
        elseif ~runtime_ok
            conclusion = "runtime_cap_exceeded";
            reason = "runtime_cap_exceeded";
        else
            conclusion = "bounded_n32_manual_smoke_failed";
            reason = string(run_info.reason);
        end
        output_path = "";
        if isfield(result, 'output_path')
            output_path = string(result.output_path);
        end
    catch err
        run_info = struct('success', false, 'reason', ...
            ['run_error:' err.identifier], 'num_steps_completed', 0, ...
            'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
            'max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
            'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
            'runtime_total', toc(t_total));
        check = struct('pass', false, 'fail_reasons', {{'run_error'}}, ...
            'warnings', {{}}, 'pressure_diagnostic_only', true);
        runtime_total = run_info.runtime_total;
        success = false;
        conclusion = "bounded_n32_manual_smoke_failed";
        reason = string(run_info.reason);
        output_path = "";
    end

    case32 = struct();
    case32.manual_only = true;
    case32.success = logical(success);
    case32.reason = reason;
    case32.conclusion = conclusion;
    case32.Nx = opts32.Nx;
    case32.Ny = opts32.Ny;
    case32.num_steps = opts32.num_steps;
    case32.num_steps_completed = get_field(run_info, ...
        'num_steps_completed', 0);
    case32.max_div_after_projection = get_field(run_info, ...
        'max_div_after_projection', NaN);
    case32.min_q_margin = get_field(run_info, 'min_q_margin', NaN);
    case32.max_closure_iter = get_field(run_info, 'max_closure_iter', NaN);
    case32.max_closure_grad_norm = get_field(run_info, ...
        'max_closure_grad_norm', NaN);
    case32.closure_failure_count = get_field(run_info, ...
        'closure_failure_count', NaN);
    case32.newton_failure_count = get_field(run_info, ...
        'newton_failure_count', NaN);
    case32.runtime_total = runtime_total;
    case32.runtime_cap_seconds = runtime_cap;
    case32.threshold_check = check;
    case32.output_path = output_path;
    case32.pressure_diagnostic_only = true;
    case32.production_validated = false;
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
