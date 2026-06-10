function diag = test_BE2_make_full_forced_exact_history()
%TEST_BE2_MAKE_FULL_FORCED_EXACT_HISTORY Round 30 exact startup history.
    [ops, params, opts] = setup_case();
    state0 = BE2_make_full_forced_exact_history(0.0, params.dt, ops, params, opts);
    if ~isequal(size(state0.q_prev), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state0.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state0.v_cur), [ops.Ny, ops.Nx, 3])
        error('test_BE2_make_full_forced_exact_history:BadShape', ...
            'exact history fields have incorrect shapes.');
    end
    if ~state0.history_info.q_prev_admissible || ~state0.history_info.q_cur_admissible || ...
            state0.history_info.q_cur_margin.min_distance_to_lower < 0.25
        error('test_BE2_make_full_forced_exact_history:BadQ', ...
            'exact history q fields are not safely admissible.');
    end
    if state0.history_info.max_qbar_projection_count ~= 0
        error('test_BE2_make_full_forced_exact_history:ProjectionLimiter', ...
            'exact history must stay inside the qbar projection-free regime.');
    end
    if max(state0.history_info.div_v_prev_l2, state0.history_info.div_v_cur_l2) > 1.0e-12 || ...
            abs(state0.history_info.pressure_mean_cur) > 1.0e-12
        error('test_BE2_make_full_forced_exact_history:BadVP', ...
            'exact history velocity/pressure diagnostics are invalid.');
    end

    diag = struct();
    diag.startup_mode = state0.startup_mode;
    diag.q_cur_distance_to_lower = state0.history_info.q_cur_margin.min_distance_to_lower;
    diag.qbar_projection_count = state0.history_info.max_qbar_projection_count;
    diag.div_v_cur_l2 = state0.history_info.div_v_cur_l2;
    diag.pressure_mean_cur = state0.history_info.pressure_mean_cur;
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2));
    opts = BE2_default_options(struct('manufactured_q_amplitude', 1.0e-3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true));
end
