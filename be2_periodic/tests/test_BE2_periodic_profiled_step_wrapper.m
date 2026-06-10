function diag = test_BE2_periodic_profiled_step_wrapper()
%TEST_BE2_PERIODIC_PROFILED_STEP_WRAPPER Round 44 profiled step smoke.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 2, 'profile_runtime', true));
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    [state1, startup_info] = BE2_step1_full_parameter_startup_periodic( ...
        state0, ops, params, opts);
    if ~startup_info.converged
        error('test_BE2_periodic_profiled_step_wrapper:StartupFailed', ...
            'startup did not converge.');
    end
    [state2, step_info] = BE2_periodic_profiled_step_wrapper( ...
        state1, ops, params, opts);
    q_margin = BE2_q_margin_diagnostics(state2.q_cur, opts);
    if ~all(isfinite(state2.q_cur(:))) || ~all(isfinite(state2.v_cur(:))) || ...
            ~q_margin.is_admissible
        error('test_BE2_periodic_profiled_step_wrapper:BadState', ...
            'profiled step returned bad state.');
    end
    required = {'step_total', 'inner_solver_total', 'projection_total', ...
        'newton_total', 'gmres_total', 'closure_total'};
    for k = 1:numel(required)
        if ~isfield(step_info.timing, required{k})
            error('test_BE2_periodic_profiled_step_wrapper:MissingTiming', ...
                'missing %s.', required{k});
        end
    end
    diag = struct();
    diag.success = step_info.success;
    diag.step_total = step_info.timing.step_total;
    diag.inner_solver_total = step_info.timing.inner_solver_total;
    diag.q_margin_min = q_margin.min_distance_to_lower;
    diag.used_analytic_jvp = step_info.used_analytic_jvp;
end
