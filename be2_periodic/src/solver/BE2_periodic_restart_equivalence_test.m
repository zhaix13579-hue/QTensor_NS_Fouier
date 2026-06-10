function eq = BE2_periodic_restart_equivalence_test(opts)
%BE2_PERIODIC_RESTART_EQUIVALENCE_TEST Compare direct and restarted runs.
    t_total = tic;
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    total_steps = get_raw_value(raw, 'num_steps_total', 6);
    split_step = get_raw_value(raw, 'split_step', 3);
    tolerance = get_raw_value(raw, 'tolerance', 1.0e-10);
    if split_step <= 0 || split_step >= total_steps
        error('BE2_periodic_restart_equivalence_test:BadSplit', ...
            'split_step must satisfy 0 < split_step < num_steps_total.');
    end

    base_raw = raw;
    base_raw.Nx = get_raw_value(raw, 'Nx', 4);
    base_raw.Ny = get_raw_value(raw, 'Ny', 4);
    base_raw.initial_case = get_raw_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    base_raw.output_stride = get_raw_value(raw, 'output_stride', 1);
    base_raw.save_restart_history = true;
    base_raw.save_lightweight = false;

    full_raw = base_raw;
    full_raw.num_steps = total_steps;
    full_raw.T = [];
    full_opts = BE2_make_periodic_solver_options(full_raw);
    [result_full, info_full] = BE2_run_periodic_case(full_opts);

    out_dir = get_raw_value(raw, 'output_dir', fullfile(tempdir, ...
        'be2_round39_restart_equivalence'));
    part_raw = base_raw;
    part_raw.num_steps = split_step;
    part_raw.T = [];
    part_raw.save_lightweight = true;
    part_raw.output_dir = out_dir;
    part_raw.output_basename = get_raw_value(raw, 'output_basename', ...
        'round39_restart_seed');
    part_opts = BE2_make_periodic_solver_options(part_raw);
    [result_part, info_part] = BE2_run_periodic_case(part_opts);

    restart_steps = total_steps - split_step;
    restart_opts = struct('num_steps', restart_steps, 'T', [], ...
        'save_restart_history', true, 'save_lightweight', false);
    if isfield(raw, 'export_dir')
        restart_opts.export_dir = raw.export_dir;
    end
    [result_restart, info_restart] = BE2_restart_periodic_case_from_lightweight( ...
        result_part.output_path, restart_opts);

    q_l2 = state_l2(result_full.final_state.q_cur, ...
        result_restart.final_state.q_cur);
    v_l2 = state_l2(result_full.final_state.v_cur, ...
        result_restart.final_state.v_cur);
    combined_qv_l2 = combined_l2(result_full.final_state.q_cur, ...
        result_restart.final_state.q_cur, result_full.final_state.v_cur, ...
        result_restart.final_state.v_cur);
    p_zero_mean_l2 = pressure_l2(result_full.final_state.p_cur, ...
        result_restart.final_state.p_cur);

    eq = struct();
    eq.q_l2 = q_l2;
    eq.v_l2 = v_l2;
    eq.combined_qv_l2 = combined_qv_l2;
    eq.p_zero_mean_l2 = p_zero_mean_l2;
    eq.final_step_full = result_full.final_state.step;
    eq.final_step_restart = result_restart.final_state.step;
    eq.uninterrupted_success = info_full.success;
    eq.split_success = info_part.success;
    eq.restart_success = info_restart.success;
    eq.num_steps_total = total_steps;
    eq.split_step = split_step;
    eq.success = info_full.success && info_part.success && info_restart.success && ...
        q_l2 <= tolerance && v_l2 <= tolerance && ...
        combined_qv_l2 <= tolerance && ...
        eq.final_step_full == total_steps && eq.final_step_restart == total_steps;
    eq.reason = choose_reason(eq, info_full, info_part, info_restart, tolerance);
    eq.tolerance = tolerance;
    eq.pressure_diagnostic_only = true;
    eq.output_path = result_part.output_path;
    eq.runtime_total = toc(t_total);
end

function value = get_raw_value(s, name, default_value)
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

function reason = choose_reason(eq, info_full, info_part, info_restart, tolerance)
    if ~info_full.success
        reason = string(['uninterrupted_failed:' info_full.reason]);
    elseif ~info_part.success
        reason = string(['split_seed_failed:' info_part.reason]);
    elseif ~info_restart.success
        reason = string(['restart_failed:' info_restart.reason]);
    elseif eq.final_step_full ~= eq.num_steps_total || ...
            eq.final_step_restart ~= eq.num_steps_total
        reason = "final_step_mismatch";
    elseif eq.q_l2 > tolerance || eq.v_l2 > tolerance || ...
            eq.combined_qv_l2 > tolerance
        reason = "qv_restart_difference_exceeded";
    else
        reason = "restart_equivalence_passed";
    end
end
