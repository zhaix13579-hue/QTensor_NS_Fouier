function diag = test_BE2_step_summary_diagnostics()
%TEST_BE2_STEP_SUMMARY_DIAGNOSTICS Checks stable smoke-step summary fields.
    [fields, ops, params, opts] = smooth_case();
    [state_new, step_info] = BE2_step2_newton_smoke( ...
        fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, ...
        fields.p_cur, ops, params, opts);
    state_before = state_new;
    info_before = step_info;

    summary = BE2_step_summary_fixture(state_new, step_info, ops, params, opts);
    compact = BE2_step_diagnostics_summary(step_info);
    margin = BE2_q_margin_diagnostics(state_new.q_cur, opts);

    required = {'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'iterations', 'accepted_alpha_history', ...
        'gmres_relres', 'used_analytic_jvp', 'div_before_projection', ...
        'div_after_projection', 'div_reduction_ratio', 'pressure_mean', ...
        'q_min_lambda', 'q_max_lambda', 'q_distance_to_lower', ...
        'q_distance_to_upper', 'q_admissible', 'q_close_to_boundary', ...
        'state_shift_ok', 'step_accepted', 'reason'};
    for k = 1:numel(required)
        if ~isfield(summary, required{k})
            error('test_BE2_step_summary_diagnostics:MissingField', ...
                'summary missing field %s.', required{k});
        end
    end

    numeric_values = [summary.initial_residual_norm, summary.final_residual_norm, ...
        summary.residual_reduction_ratio, summary.iterations, ...
        summary.accepted_alpha_history(:).', summary.gmres_relres(:).', ...
        summary.div_before_projection, summary.div_after_projection, ...
        summary.div_reduction_ratio, summary.pressure_mean, ...
        summary.q_min_lambda, summary.q_max_lambda, ...
        summary.q_distance_to_lower, summary.q_distance_to_upper];
    if any(~isfinite(numeric_values))
        error('test_BE2_step_summary_diagnostics:NonFinite', ...
            'summary contains NaN/Inf.');
    end
    if summary.final_residual_norm >= summary.initial_residual_norm || ...
            summary.div_reduction_ratio >= 1.0e-6 || abs(summary.pressure_mean) > 1.0e-10
        error('test_BE2_step_summary_diagnostics:BadStepMetrics', ...
            'step summary metrics are outside smoke thresholds.');
    end
    if ~summary.q_admissible || ~summary.used_analytic_jvp || ...
            ~summary.step_accepted || ~summary.state_shift_ok
        error('test_BE2_step_summary_diagnostics:BadFlags', ...
            'summary flags should be true for the smooth Newton smoke step.');
    end

    assert_below(abs(summary.initial_residual_norm - compact.initial_residual_norm), 0, 'initial residual');
    assert_below(abs(summary.final_residual_norm - compact.final_residual_norm), 0, 'final residual');
    assert_below(abs(summary.q_min_lambda - margin.min_lambda), 0, 'q min lambda');
    assert_below(abs(summary.q_distance_to_lower - margin.min_distance_to_lower), 0, 'q lower margin');
    assert_state_same(state_new, state_before);
    assert_step_info_same(step_info, info_before);

    diag = struct();
    diag.initial_residual_norm = summary.initial_residual_norm;
    diag.final_residual_norm = summary.final_residual_norm;
    diag.residual_reduction_ratio = summary.residual_reduction_ratio;
    diag.iterations = summary.iterations;
    diag.div_reduction_ratio = summary.div_reduction_ratio;
    diag.pressure_mean = summary.pressure_mean;
    diag.q_distance_to_lower = summary.q_distance_to_lower;
    diag.q_distance_to_upper = summary.q_distance_to_upper;
    diag.state_shift_ok = summary.state_shift_ok;
end

function [fields, ops, params, opts] = smooth_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, ...
        'gmres_maxit', 30, 'newton_smoke_max_iter', 6, ...
        'newton_smoke_res_tol', 1.0e-10, 'q_boundary_warning_margin', 1.0e-3));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
end

function assert_state_same(a, b)
    fields = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 'v_tilde_new'};
    for k = 1:numel(fields)
        name = fields{k};
        assert_below(norm(a.(name)(:) - b.(name)(:), inf), 0, name);
    end
end

function assert_step_info_same(a, b)
    fields = {'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'div_before_projection', ...
        'div_after_projection', 'div_reduction_ratio', 'pressure_mean'};
    for k = 1:numel(fields)
        name = fields{k};
        assert_below(abs(a.(name) - b.(name)), 0, name);
    end
    assert_below(abs(double(a.step_accepted) - double(b.step_accepted)), 0, 'step accepted');
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_step_summary_diagnostics:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
