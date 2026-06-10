function diag = test_BE2_first_order_startup_state()
%TEST_BE2_FIRST_ORDER_STARTUP_STATE Startup history and projection checks.
    [state0, ops, params, opts] = startup_case();
    state0_before = state0;
    [state1, startup_info] = BE2_make_first_order_startup_state(state0, ops, params, opts);

    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 't_cur', 'step'};
    for k = 1:numel(required)
        if ~isfield(state1, required{k})
            error('test_BE2_first_order_startup_state:MissingField', ...
                'state1 missing %s.', required{k});
        end
    end
    assert_close(norm(state1.q_prev(:) - state0.q_cur(:), inf), 0, 0, 'q_prev shift');
    assert_close(norm(state1.v_prev(:) - state0.v_cur(:), inf), 0, 0, 'v_prev shift');
    assert_close(state1.t_cur, state0.t_cur + params.dt, 1.0e-15, 't_cur');
    assert_close(double(state1.step), double(state0.step + 1), 0, 'step');
    if ~startup_info.q_admissible || ~startup_info.success
        error('test_BE2_first_order_startup_state:StartupFailed', ...
            'startup q should be admissible and successful.');
    end
    if startup_info.div_after_projection > 1.0e-6 || abs(startup_info.pressure_mean) > 1.0e-10
        error('test_BE2_first_order_startup_state:BadProjection', ...
            'startup projection diagnostics are outside thresholds.');
    end
    assert_state_same(state0, state0_before);

    diag = struct();
    diag.q_prev_shift_inf = norm(state1.q_prev(:) - state0.q_cur(:), inf);
    diag.v_prev_shift_inf = norm(state1.v_prev(:) - state0.v_cur(:), inf);
    diag.q_min_lambda = startup_info.q_margin.min_lambda;
    diag.q_distance_to_lower = startup_info.q_margin.min_distance_to_lower;
    diag.div_after_projection = startup_info.div_after_projection;
    diag.pressure_mean = startup_info.pressure_mean;
    diag.residual_reduction_ratio = startup_info.residual_reduction_ratio;
    diag.success = startup_info.success;
end

function [state0, ops, params, opts] = startup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, ...
        'gmres_maxit', 30, 'newton_smoke_max_iter', 6));
    state0 = BE2_make_convergence_initial_state(ops, params, opts);
end

function assert_state_same(a, b)
    fields = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur'};
    for k = 1:numel(fields)
        name = fields{k};
        assert_close(norm(a.(name)(:) - b.(name)(:), inf), 0, 0, name);
    end
    assert_close(a.t_cur, b.t_cur, 0, 'state0 t');
    assert_close(double(a.step), double(b.step), 0, 'state0 step');
end

function assert_close(actual, expected, tol, name)
    if abs(actual - expected) > tol
        error('test_BE2_first_order_startup_state:Failed', ...
            '%s %.16e != %.16e within %.16e.', name, actual, expected, tol);
    end
end
