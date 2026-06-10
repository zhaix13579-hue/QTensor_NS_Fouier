function diag = test_BE2_residual_monitor()
%TEST_BE2_RESIDUAL_MONITOR Tests solver-independent residual monitor.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    mon = BE2_residual_monitor_init(struct());
    required = {'iterations', 'residual_norms', 'relative_residuals', ...
        'RQ_norms', 'Rv_norms', 'alpha_history', 'projection_count_history', ...
        'max_projection_correction_history', 'q_min_lambda_history', ...
        'q_max_lambda_history', 'q_num_violations_history', ...
        'div_before_projection_history', 'div_after_projection_history', ...
        'reason', 'converged'};
    for k = 1:numel(required)
        if ~isfield(mon, required{k})
            error('test_BE2_residual_monitor:MissingField', ...
                'monitor missing field %s.', required{k});
        end
    end

    R1 = (1:(8 * ops.Nx * ops.Ny)).';
    R2 = 0.5 * R1;
    terms1 = fake_terms(norm(R1(1:5:end)), norm(R1(6:8:end)), 2, 0.01);
    terms2 = fake_terms(norm(R2(1:5:end)), norm(R2(6:8:end)), 3, 0.02);
    q1 = struct('min_lambda', -0.02, 'max_lambda', 0.03, 'num_violations', 0);
    q2 = struct('min_lambda', -0.01, 'max_lambda', 0.02, 'num_violations', 0);

    R1_before = R1;
    terms1_before = terms1;
    mon = BE2_residual_monitor_update(mon, 0, R1, terms1, NaN, q1, ...
        struct('relative_scale', 10, 'div_before_projection', 2, 'div_after_projection', 1));
    mon = BE2_residual_monitor_update(mon, 1, R2, terms2, 0.5, q2, ...
        struct('relative_scale', 10, 'div_before_projection', 1, 'div_after_projection', 0.1, ...
        'reason', 'testing', 'converged', false));
    summary = BE2_residual_monitor_summary(mon);

    length_error = max(abs([numel(mon.iterations), numel(mon.residual_norms), ...
        numel(mon.alpha_history), numel(mon.q_min_lambda_history)] - 2));
    assert_below(length_error, 0, 'monitor record lengths');
    assert_below(abs(summary.initial_residual_norm - norm(R1, 2)), 0, 'initial residual');
    assert_below(abs(summary.final_residual_norm - norm(R2, 2)), 0, 'final residual');
    assert_below(abs(summary.min_residual_norm - norm(R2, 2)), 0, 'min residual');
    assert_below(abs(summary.residual_reduction_ratio - norm(R2, 2) / norm(R1, 2)), 0, ...
        'residual reduction ratio');

    mutation_error = max(norm(R1 - R1_before, inf), abs(terms1.RQ_norm - terms1_before.RQ_norm));
    assert_below(mutation_error, 0, 'monitor input mutation');

    mon_bad = BE2_residual_monitor_update(BE2_residual_monitor_init(), 0, [1; NaN], struct(), NaN, struct(), struct());
    summary_bad = BE2_residual_monitor_summary(mon_bad);
    if ~summary_bad.has_nonfinite_residual
        error('test_BE2_residual_monitor:NonFiniteNotMarked', ...
            'NaN residual was not marked.');
    end

    diag = struct();
    diag.num_records = summary.num_records;
    diag.initial_residual_norm = summary.initial_residual_norm;
    diag.final_residual_norm = summary.final_residual_norm;
    diag.min_residual_norm = summary.min_residual_norm;
    diag.residual_reduction_ratio = summary.residual_reduction_ratio;
    diag.nonfinite_marked = summary_bad.has_nonfinite_residual;
    diag.input_mutation_inf = mutation_error;
end

function terms = fake_terms(RQ_norm, Rv_norm, projection_count, max_projection_correction)
    terms = struct();
    terms.RQ_norm = RQ_norm;
    terms.Rv_norm = Rv_norm;
    terms.projection_count = projection_count;
    terms.max_projection_correction = max_projection_correction;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_residual_monitor:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
