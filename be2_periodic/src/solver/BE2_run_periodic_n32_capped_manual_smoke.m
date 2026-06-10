function case32 = BE2_run_periodic_n32_capped_manual_smoke(opts)
%BE2_RUN_PERIODIC_N32_CAPPED_MANUAL_SMOKE Manual capped n=32 smoke wrapper.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    run_requested = logical(get_raw_value(opts, 'run_requested', true));
    if ~run_requested
        case32 = not_run_case();
        return;
    end
    raw = opts;
    raw.Nx = get_raw_value(raw, 'Nx', 32);
    raw.Ny = get_raw_value(raw, 'Ny', 32);
    raw.num_steps = get_raw_value(raw, 'num_steps', 4);
    raw.initial_case = get_raw_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = get_raw_value(raw, 'save_lightweight', true);
    raw.save_restart_history = get_raw_value(raw, 'save_restart_history', true);
    raw.output_stride = get_raw_value(raw, 'output_stride', 1);
    raw.runtime_cap_seconds = get_raw_value(raw, 'runtime_cap_seconds', 900);
    longrun = BE2_run_periodic_capped_long_smoke(raw);
    case32 = struct();
    case32.status = choose_status(longrun);
    case32.success = longrun.success;
    case32.reason = longrun.reason;
    case32.num_steps_completed = longrun.num_steps_completed;
    case32.runtime_total = longrun.runtime_total;
    case32.max_div_after_projection = longrun.max_div_after_projection;
    case32.min_q_margin = longrun.min_q_margin;
    case32.closure_failure_count = longrun.closure_failure_count;
    case32.newton_failure_count = longrun.newton_failure_count;
    case32.threshold_check = longrun.threshold_check;
    case32.output_path = longrun.output_path;
    case32.pressure_diagnostic_only = true;
    case32.production_validated = false;
end

function case32 = not_run_case()
    case32 = struct();
    case32.status = "not_run_manual_only";
    case32.success = false;
    case32.reason = "not_run_manual_only";
    case32.num_steps_completed = 0;
    case32.runtime_total = 0;
    case32.max_div_after_projection = NaN;
    case32.min_q_margin = NaN;
    case32.closure_failure_count = NaN;
    case32.newton_failure_count = NaN;
    case32.threshold_check = struct();
    case32.output_path = "";
    case32.pressure_diagnostic_only = true;
    case32.production_validated = false;
end

function status = choose_status(longrun)
    if string(longrun.reason) == "runtime_cap_reached"
        status = "runtime_cap_reached";
    elseif longrun.success
        status = "completed";
    else
        status = "failed";
    end
end

function value = get_raw_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
