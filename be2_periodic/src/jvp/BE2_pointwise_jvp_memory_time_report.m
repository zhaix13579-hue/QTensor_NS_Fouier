function report = BE2_pointwise_jvp_memory_time_report(opts)
%BE2_POINTWISE_JVP_MEMORY_TIME_REPORT Bounded timing for expanded JVP split.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 8);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    repeat_count = get_value(opts, 'repeat_count', 3);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    dU = deterministic_direction(numel(U0));
    step_cache = BE2_make_step_local_cache(state0, ops, params, opts);
    build_opts = opts;
    build_opts.round51_q_cur = state0.q_cur;
    blocks = BE2_build_pointwise_tensor_blocks_expanded_periodic( ...
        U0, step_cache, ops, params, build_opts);
    op = BE2_make_jvp_operator_periodic(U0, state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, state0.p_cur, ops, params, opts);

    before = zeros(repeat_count, 1);
    after = zeros(repeat_count, 1);
    local_apply = zeros(repeat_count, 1);
    for k = 1:repeat_count
        t0 = tic;
        y0 = BE2_apply_jvp_operator_periodic(op, dU); %#ok<NASGU>
        before(k) = toc(t0);
        t1 = tic;
        yl = BE2_apply_pointwise_tensor_blocks_expanded_periodic( ...
            blocks, dU, opts); %#ok<NASGU>
        local_apply(k) = toc(t1);
        t2 = tic;
        y1 = BE2_apply_jvp_operator_periodic(op, dU); %#ok<NASGU>
        yl = BE2_apply_pointwise_tensor_blocks_expanded_periodic( ...
            blocks, dU, opts); %#ok<NASGU>
        after(k) = toc(t2);
    end

    audit = BE2_jvp_expanded_pointwise_equivalence_audit(opts);
    report = struct();
    report.grid = opts.Nx;
    report.repeat_count = repeat_count;
    report.original_jvp_time_mean = mean(before);
    report.pointwise_apply_time_mean = mean(local_apply);
    report.expanded_full_path_time_mean = mean(after);
    report.runtime_before = report.original_jvp_time_mean;
    report.runtime_after = report.expanded_full_path_time_mean;
    report.speedup_expanded_full_path = report.runtime_before ./ ...
        max(report.runtime_after, eps);
    report.speedup_local_apply_vs_full_jvp = report.runtime_before ./ ...
        max(report.pointwise_apply_time_mean, eps);
    report.block_storage_entries = numel(blocks.Aqq) + numel(blocks.Aqv) + ...
        numel(blocks.Avq) + numel(blocks.Avv);
    report.equivalence_pass = audit.success;
    report.jvp_rel_error = audit.jvp_rel_error;
    report.uses_global_sparse = false;
    report.uses_finite_difference_jvp = false;
    report.split_completeness = audit.split_completeness;
    report.production_validated = false;
    report.pressure_diagnostic_only = true;
end

function dU = deterministic_direction(n)
    idx = (1:n).';
    dU = sin(0.13 .* idx) + 0.3 .* cos(0.05 .* idx);
    dU = dU ./ max(1, norm(dU, 2));
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
