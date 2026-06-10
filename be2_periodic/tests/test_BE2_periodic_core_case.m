function diag = test_BE2_periodic_core_case()
%TEST_BE2_PERIODIC_CORE_CASE Smoke-test the trimmed periodic BE2 core branch.
    startup_be2();
    out = fullfile(tempdir, 'be2_periodic_core_case_test');
    [result, run_info, opts] = run_BE2_periodic_core_case(struct( ...
        'output_dir', out, ...
        'output_basename', 'periodic_BE2_core_case_test'));

    if ~run_info.success
        error('test_BE2_periodic_core_case:RunFailed', ...
            'core runner failed: %s.', char(run_info.reason));
    end
    if run_info.num_steps_completed ~= opts.num_steps
        error('test_BE2_periodic_core_case:WrongStepCount', ...
            'unexpected completed step count.');
    end
    if run_info.min_q_margin <= 0
        error('test_BE2_periodic_core_case:BadQMargin', ...
            'q margin should remain positive.');
    end
    if run_info.max_div_after_projection > opts.threshold_max_div_after_projection
        error('test_BE2_periodic_core_case:ProjectionThreshold', ...
            'velocity projection threshold exceeded.');
    end
    if opts.production_validated || ~opts.pressure_diagnostic_only
        error('test_BE2_periodic_core_case:BadStatusFlags', ...
            'core branch status flags are wrong.');
    end
    if opts.uses_finite_difference_jvp || opts.uses_residual_differencing_matvec
        error('test_BE2_periodic_core_case:ForbiddenJvpPath', ...
            'core run must use the analytic matrix-free JVP path.');
    end
    if ~opts.use_round53_pointwise_closure_blocks
        error('test_BE2_periodic_core_case:Round53PathDisabled', ...
            'core example should exercise the Round 53 pointwise closure path.');
    end
    if ~final_state_finite(result)
        error('test_BE2_periodic_core_case:NonfiniteResult', ...
            'final q/v/p state contains nonfinite values.');
    end
    require_file(result.output_path, 'lightweight output');

    diag = struct();
    diag.success = true;
    diag.num_steps_completed = run_info.num_steps_completed;
    diag.max_div_after_projection = run_info.max_div_after_projection;
    diag.min_q_margin = run_info.min_q_margin;
    diag.output_path = string(result.output_path);
end

function require_file(path_value, label)
    if exist(char(path_value), 'file') ~= 2
        error('test_BE2_periodic_core_case:MissingFile', ...
            'missing %s: %s.', label, char(path_value));
    end
end

function tf = final_state_finite(result)
    tf = isstruct(result) && isfield(result, 'final_state') && ...
        isfield(result.final_state, 'q_cur') && ...
        isfield(result.final_state, 'v_cur') && ...
        isfield(result.final_state, 'p_cur') && ...
        all(isfinite(result.final_state.q_cur(:))) && ...
        all(isfinite(result.final_state.v_cur(:))) && ...
        all(isfinite(result.final_state.p_cur(:)));
end
