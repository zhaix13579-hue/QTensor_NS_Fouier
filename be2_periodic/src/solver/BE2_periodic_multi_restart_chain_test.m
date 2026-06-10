function chain = BE2_periodic_multi_restart_chain_test(opts)
%BE2_PERIODIC_MULTI_RESTART_CHAIN_TEST Validate repeated restart segments.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    total_steps = get_raw_value(raw, 'total_steps', 8);
    segment_steps = get_raw_value(raw, 'segment_steps', 2);
    tolerance = get_raw_value(raw, 'tolerance', 1.0e-9);
    if segment_steps <= 0 || total_steps <= segment_steps
        error('BE2_periodic_multi_restart_chain_test:BadSegments', ...
            'total_steps must be larger than segment_steps.');
    end

    base_raw = raw;
    base_raw.Nx = get_raw_value(raw, 'Nx', 8);
    base_raw.Ny = get_raw_value(raw, 'Ny', 8);
    base_raw.initial_case = get_raw_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    base_raw.output_stride = get_raw_value(raw, 'output_stride', 1);
    base_raw.save_restart_history = true;

    full_raw = base_raw;
    full_raw.num_steps = total_steps;
    full_raw.T = [];
    full_raw.save_lightweight = false;
    full_opts = BE2_make_periodic_solver_options(full_raw);
    [result_full, info_full] = BE2_run_periodic_case(full_opts);

    out_dir = get_raw_value(raw, 'output_dir', fullfile(tempdir, ...
        'be2_round40_restart_chain'));
    part_raw = base_raw;
    part_raw.num_steps = min(segment_steps, total_steps);
    part_raw.T = [];
    part_raw.save_lightweight = true;
    part_raw.output_dir = out_dir;
    part_raw.output_basename = "round40_chain_segment_01";
    part_opts = BE2_make_periodic_solver_options(part_raw);
    [result_chain, info_part] = BE2_run_periodic_case(part_opts);

    restart_flags = logical(info_part.success);
    restart_paths = string(result_chain.output_path);
    current_path = result_chain.output_path;
    current_step = result_chain.final_state.step;
    segment_id = 1;
    segment_failures = get_field(info_part, 'newton_failure_count', 0);

    while info_part.success && current_step < total_steps
        segment_id = segment_id + 1;
        steps_now = min(segment_steps, total_steps - current_step);
        restart_opts = base_raw;
        restart_opts.num_steps = steps_now;
        restart_opts.T = [];
        restart_opts.save_lightweight = false;
        restart_opts.save_restart_history = true;
        [result_chain, info_part] = BE2_restart_periodic_case_from_lightweight( ...
            current_path, restart_opts);
        restart_flags(end + 1, 1) = logical(info_part.success); %#ok<AGROW>
        segment_failures = segment_failures + ...
            get_field(info_part, 'newton_failure_count', 0);
        current_step = result_chain.final_state.step;
        save_opts = BE2_make_periodic_solver_options(base_raw);
        save_opts.num_steps = current_step;
        save_opts.T = [];
        save_opts.save_restart_history = true;
        save_opts.output_stride = base_raw.output_stride;
        save_opts.output_dir = out_dir;
        save_opts.output_basename = sprintf('round40_chain_segment_%02d', ...
            segment_id);
        current_path = BE2_save_periodic_run_lightweight(result_chain, save_opts);
        restart_paths(end + 1, 1) = string(current_path); %#ok<AGROW>
    end

    summary = BE2_periodic_solver_summary(result_chain.history);
    q_l2 = state_l2(result_full.final_state.q_cur, ...
        result_chain.final_state.q_cur);
    v_l2 = state_l2(result_full.final_state.v_cur, ...
        result_chain.final_state.v_cur);
    combined_qv_l2 = combined_l2(result_full.final_state.q_cur, ...
        result_chain.final_state.q_cur, result_full.final_state.v_cur, ...
        result_chain.final_state.v_cur);
    p_zero_mean_l2 = pressure_l2(result_full.final_state.p_cur, ...
        result_chain.final_state.p_cur);

    chain = struct();
    chain.success = info_full.success && all(restart_flags) && ...
        q_l2 <= tolerance && v_l2 <= tolerance && ...
        combined_qv_l2 <= tolerance && ...
        get_field(summary, 'closure_failure_count', 0) == 0 && ...
        segment_failures == 0 && ...
        result_full.final_state.step == total_steps && ...
        result_chain.final_state.step == total_steps;
    chain.reason = choose_reason(chain.success, info_full, restart_flags, ...
        q_l2, v_l2, combined_qv_l2, tolerance);
    chain.num_segments = numel(restart_flags);
    chain.q_l2 = q_l2;
    chain.v_l2 = v_l2;
    chain.combined_qv_l2 = combined_qv_l2;
    chain.p_zero_mean_l2 = p_zero_mean_l2;
    chain.max_div_after_projection = get_field(summary, ...
        'max_div_after_projection', NaN);
    chain.min_q_margin = get_field(summary, 'min_q_margin', NaN);
    chain.closure_failure_count = get_field(summary, ...
        'closure_failure_count', NaN);
    chain.newton_failure_count = segment_failures;
    chain.restart_success_flags = restart_flags;
    chain.restart_paths = restart_paths;
    chain.final_step_full = result_full.final_state.step;
    chain.final_step_chain = result_chain.final_state.step;
    chain.tolerance = tolerance;
    chain.pressure_diagnostic_only = true;
    chain.runtime_total = toc(t_total);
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

function value = state_l2(a, b)
    d = double(a(:)) - double(b(:));
    value = sqrt(mean(d .^ 2));
end

function value = combined_l2(q1, q2, v1, v2)
    dq = double(q1(:)) - double(q2(:));
    dv = double(v1(:)) - double(v2(:));
    value = sqrt((sum(dq .^ 2) + sum(dv .^ 2)) / ...
        (numel(dq) + numel(dv)));
end

function value = pressure_l2(p1, p2)
    a = double(p1(:));
    b = double(p2(:));
    a = a - mean(a);
    b = b - mean(b);
    value = sqrt(mean((a - b) .^ 2));
end

function reason = choose_reason(success, info_full, restart_flags, q_l2, ...
        v_l2, combined_qv_l2, tolerance)
    if success
        reason = "multi_restart_chain_passed";
    elseif ~info_full.success
        reason = string(['uninterrupted_failed:' info_full.reason]);
    elseif ~all(restart_flags)
        reason = "restart_segment_failed";
    elseif q_l2 > tolerance || v_l2 > tolerance || combined_qv_l2 > tolerance
        reason = "qv_restart_chain_difference_exceeded";
    else
        reason = "diagnostic_threshold_failed";
    end
end
