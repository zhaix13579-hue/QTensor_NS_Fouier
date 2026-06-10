function diag = test_BE2_make_periodic_initial_state()
%TEST_BE2_MAKE_PERIODIC_INITIAL_STATE Round 37 initial state contract.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'save_lightweight', false));
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_default_params(struct('dt', opts.dt));
    cases = ["case_01_near_isotropic_smooth", ...
        "case_02_velocity_vortex_smooth", ...
        "case_03_mixed_qv_smooth"];

    min_margin = inf;
    max_div = 0;
    for k = 1:numel(cases)
        opts.initial_case = cases(k);
        state0 = BE2_make_periodic_initial_state(ops, params, opts);
        require_fields(state0, {'q_cur', 'v_cur', 'p_cur', 't_cur', ...
            'step', 'metadata'});
        assert_finite(state0.q_cur, 'q_cur');
        assert_finite(state0.v_cur, 'v_cur');
        assert_finite(state0.p_cur, 'p_cur');
        if ~isequal(size(state0.q_cur), [ops.Ny, ops.Nx, 5]) || ...
                ~isequal(size(state0.v_cur), [ops.Ny, ops.Nx, 3]) || ...
                ~isequal(size(state0.p_cur), [ops.Ny, ops.Nx])
            error('test_BE2_make_periodic_initial_state:BadShape', ...
                'initial fields have wrong shape.');
        end
        q_margin = BE2_q_margin_diagnostics(state0.q_cur, opts);
        if ~q_margin.is_admissible || q_margin.min_distance_to_lower < 0.05
            error('test_BE2_make_periodic_initial_state:BadQMargin', ...
                'initial q is not safely admissible.');
        end
        div_norm = norm(BE2_periodic_divergence(state0.v_cur, ops), 2);
        if div_norm > 1.0e-8
            error('test_BE2_make_periodic_initial_state:BadDivergence', ...
                'projected initial velocity divergence is too large.');
        end
        if abs(mean(state0.p_cur(:))) > 1.0e-12
            error('test_BE2_make_periodic_initial_state:BadPressureMean', ...
                'initial pressure must have zero mean.');
        end
        min_margin = min(min_margin, q_margin.min_distance_to_lower);
        max_div = max(max_div, div_norm);
    end

    diag = struct();
    diag.case_count = numel(cases);
    diag.min_q_margin = min_margin;
    diag.max_initial_divergence = max_div;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_make_periodic_initial_state:MissingField', ...
                'missing state0.%s.', names{k});
        end
    end
end

function assert_finite(x, label)
    if ~all(isfinite(x(:)))
        error('test_BE2_make_periodic_initial_state:NonFinite', ...
            '%s contains NaN or Inf.', label);
    end
end
