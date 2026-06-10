function diag = test_BE2_round53_solver_smoke()
%TEST_BE2_ROUND53_SOLVER_SMOKE Small run with pointwise closure blocks on.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 3, 'output_stride', 1, 'save_lightweight', false, ...
        'use_round53_pointwise_closure_blocks', true));
    [result, run_info] = BE2_run_periodic_case(opts);
    if ~run_info.success || ~strcmp(run_info.reason, 'completed')
        error('test_BE2_round53_solver_smoke:RunFailed', ...
            'Round 53 solver smoke failed: %s.', run_info.reason);
    end
    if run_info.num_steps_completed ~= opts.num_steps || ...
            result.final_state.step ~= opts.num_steps
        error('test_BE2_round53_solver_smoke:BadStepCount', ...
            'Round 53 solver smoke did not complete the requested steps.');
    end
    if run_info.min_q_margin <= 0 || ...
            run_info.max_div_after_projection > 1.0e-5 || ...
            any_nonfinite_state(result.final_state)
        error('test_BE2_round53_solver_smoke:BadState', ...
            'final state, admissibility, or projection diagnostic failed.');
    end
    if ~opts.pressure_diagnostic_only || opts.production_validated
        error('test_BE2_round53_solver_smoke:BadPolicy', ...
            'pressure/product maturity policy flags changed.');
    end
    diag = struct();
    diag.num_steps_completed = run_info.num_steps_completed;
    diag.max_div_after_projection = run_info.max_div_after_projection;
    diag.min_q_margin = run_info.min_q_margin;
    diag.pressure_diagnostic_only = opts.pressure_diagnostic_only;
    diag.production_validated = opts.production_validated;
end

function tf = any_nonfinite_state(s)
    tf = any(~isfinite(s.q_cur(:))) || any(~isfinite(s.v_cur(:))) || ...
        any(~isfinite(s.p_cur(:)));
end
