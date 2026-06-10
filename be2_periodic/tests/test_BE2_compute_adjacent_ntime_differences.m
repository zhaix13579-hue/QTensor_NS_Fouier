function diag = test_BE2_compute_adjacent_ntime_differences()
%TEST_BE2_COMPUTE_ADJACENT_NTIME_DIFFERENCES Synthetic metric audit.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    results = make_results(ops);
    diffs = BE2_compute_adjacent_ntime_differences(results, struct());
    required = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'gradp_l2'};
    for k = 1:numel(required)
        values = diffs.(required{k});
        if any(~isfinite(values)) || any(values < 0)
            error('test_BE2_compute_adjacent_ntime_differences:BadMetric', ...
                '%s must be finite and nonnegative.', required{k});
        end
    end
    if abs(diffs.q_l2(1) - 2.0) > 1.0e-14 || ...
            abs(diffs.v_l2(1) - 3.0) > 1.0e-14 || ...
            abs(diffs.vtilde_l2(1) - 5.0) > 1.0e-14
        error('test_BE2_compute_adjacent_ntime_differences:WrongNorm', ...
            'synthetic q/v/vtilde norms are incorrect.');
    end
    if abs(diffs.combined_qv_l2(1) - sqrt(13)) > 1.0e-14
        error('test_BE2_compute_adjacent_ntime_differences:PressureInCombined', ...
            'combined_qv_l2 must contain q and v only.');
    end
    if diffs.p_zero_mean_l2(1) > 1.0e-12 || diffs.gradp_l2(1) > 1.0e-12
        error('test_BE2_compute_adjacent_ntime_differences:BadPressureGauge', ...
            'constant pressure offset must be removed.');
    end

    diag = struct();
    diag.q_l2 = diffs.q_l2;
    diag.v_l2 = diffs.v_l2;
    diag.vtilde_l2 = diffs.vtilde_l2;
    diag.combined_qv_l2 = diffs.combined_qv_l2;
    diag.p_zero_mean_l2 = diffs.p_zero_mean_l2;
    diag.gradp_l2 = diffs.gradp_l2;
    diag.valid = diffs.valid;
end

function results = make_results(ops)
    q0 = zeros(ops.Ny, ops.Nx, 5);
    v0 = zeros(ops.Ny, ops.Nx, 3);
    p0 = zeros(ops.Ny, ops.Nx);
    results = cell(3, 1);
    results{1} = make_result(q0, v0, v0, p0, ops, 2);
    results{2} = make_result(q0 + 2.0, v0 + 3.0, v0 + 5.0, p0 + 100.0, ops, 4);
    results{3} = make_result(q0 + 2.5, v0 + 3.75, v0 + 6.25, ...
        100.0 + sin(ops.X) .* sin(ops.Y), ops, 8);
end

function result = make_result(q, v, vt, p, ops, ntime)
    result = struct();
    result.ntime = ntime;
    result.dt = 1.0 / ntime;
    result.T = 1.0;
    result.Nx = ops.Nx;
    result.Ny = ops.Ny;
    result.ops = ops;
    result.vtilde_final = vt;
    result.state_final = struct('q_cur', q, 'v_cur', v, 'p_cur', p);
    result.run_info = struct('success', true);
end
