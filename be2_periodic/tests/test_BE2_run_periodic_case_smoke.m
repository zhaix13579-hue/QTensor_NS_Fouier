function diag = test_BE2_run_periodic_case_smoke()
%TEST_BE2_RUN_PERIODIC_CASE_SMOKE Short Round 37 runner smoke test.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 3, 'output_stride', 1, 'save_lightweight', false));
    [result, run_info] = BE2_run_periodic_case(opts);

    require_fields(result, {'final_state', 'saved_states_light', ...
        'history', 'summary'});
    require_fields(run_info, {'success', 'reason', 'num_steps_completed', ...
        'max_residual_reduction_ratio', 'max_div_after_projection', ...
        'min_q_margin', 'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', 'runtime_total'});

    if ~run_info.success || ~strcmp(run_info.reason, 'completed')
        error('test_BE2_run_periodic_case_smoke:RunFailed', ...
            'short run failed: %s.', run_info.reason);
    end
    if run_info.num_steps_completed ~= opts.num_steps || ...
            numel(result.history) ~= opts.num_steps + 1 || ...
            result.final_state.step ~= opts.num_steps
        error('test_BE2_run_periodic_case_smoke:BadRunLength', ...
            'history or completed step count is wrong.');
    end
    assert_finite(result.final_state.q_cur, 'q_cur');
    assert_finite(result.final_state.v_cur, 'v_cur');
    assert_finite(result.final_state.p_cur, 'p_cur');

    allowed_saved_fields = {'q_cur', 'v_cur', 'p_cur', 'time', 'step'};
    saved_fields = fieldnames(result.saved_states_light);
    if numel(result.saved_states_light) ~= opts.num_steps + 1 || ...
            ~all(ismember(saved_fields, allowed_saved_fields))
        error('test_BE2_run_periodic_case_smoke:BadLightweightState', ...
            'saved states are not lightweight.');
    end
    heavy = {'M', 'M_inv', 'N', 'M4', 'J', 'Krylov', ...
        'closure_heavy_blocks'};
    for k = 1:numel(heavy)
        if isfield(result, heavy{k}) || isfield(result.saved_states_light, heavy{k})
            error('test_BE2_run_periodic_case_smoke:HeavyOutputSaved', ...
                'heavy field %s should not be saved.', heavy{k});
        end
    end

    diag = struct();
    diag.history_length = numel(result.history);
    diag.saved_state_count = numel(result.saved_states_light);
    diag.final_step = result.final_state.step;
    diag.max_div_after_projection = run_info.max_div_after_projection;
    diag.min_q_margin = run_info.min_q_margin;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_run_periodic_case_smoke:MissingField', ...
                'missing field %s.', names{k});
        end
    end
end

function assert_finite(x, label)
    if ~all(isfinite(x(:)))
        error('test_BE2_run_periodic_case_smoke:NonFinite', ...
            '%s contains NaN or Inf.', label);
    end
end
