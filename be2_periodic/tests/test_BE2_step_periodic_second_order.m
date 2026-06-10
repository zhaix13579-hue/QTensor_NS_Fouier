function diag = test_BE2_step_periodic_second_order()
%TEST_BE2_STEP_PERIODIC_SECOND_ORDER One production-candidate BE2 step.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 2, 'save_lightweight', false));
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_default_params(struct('dt', opts.dt));
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    [state1, startup_info] = BE2_step1_full_parameter_startup_periodic( ...
        state0, ops, params, opts);
    if ~startup_info.converged
        error('test_BE2_step_periodic_second_order:StartupFailed', ...
            'startup did not converge: %s.', startup_info.reason);
    end

    [state2, step_info] = BE2_step_periodic_second_order(state1, ops, params, opts);
    required = {'success', 'reason', 'newton_iterations', 'gmres_iterations', ...
        'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'q_admissible', 'q_margin_min', ...
        'qbar_projection_count', 'div_before_projection', ...
        'div_after_projection', 'pressure_mean', 'closure', ...
        'used_analytic_jvp', 'used_second_order_projection', 'runtime'};
    require_fields(step_info, required);

    if ~step_info.success || ~strcmp(char(step_info.reason), 'accepted')
        error('test_BE2_step_periodic_second_order:StepFailed', ...
            'second-order step failed: %s.', step_info.reason);
    end
    if state2.step ~= 2 || abs(state2.t_cur - 2 * opts.dt) > 1.0e-14
        error('test_BE2_step_periodic_second_order:BadStateShift', ...
            'state time/step did not advance correctly.');
    end
    if ~isequal(state2.q_prev, state1.q_cur) || ~isequal(state2.v_prev, state1.v_cur)
        error('test_BE2_step_periodic_second_order:BadHistoryShift', ...
            'second-order history shift is wrong.');
    end
    if ~step_info.q_admissible || step_info.q_margin_min <= 0 || ...
            step_info.div_after_projection > 1.0e-5 || ...
            abs(step_info.pressure_mean) > 1.0e-12 || ...
            ~step_info.used_analytic_jvp || ...
            ~step_info.used_second_order_projection
        error('test_BE2_step_periodic_second_order:BadDiagnostics', ...
            'step diagnostics violate Round 37 policy.');
    end
    require_fields(step_info.closure, {'max_closure_iter', ...
        'max_closure_grad_norm', 'closure_failure_count', ...
        'closure_reset_count', 'closure_line_search_failure_count'});

    diag = struct();
    diag.newton_iterations = step_info.newton_iterations;
    diag.gmres_iterations = step_info.gmres_iterations;
    diag.final_residual_norm = step_info.final_residual_norm;
    diag.div_after_projection = step_info.div_after_projection;
    diag.q_margin_min = step_info.q_margin_min;
    diag.max_closure_iter = step_info.closure.max_closure_iter;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_step_periodic_second_order:MissingField', ...
                'missing field %s.', names{k});
        end
    end
end
