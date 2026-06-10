function diag = test_BE2_load_periodic_run_lightweight()
%TEST_BE2_LOAD_PERIODIC_RUN_LIGHTWEIGHT Round 38 load workflow.
    out = fullfile(tempdir, 'be2_round38_load');
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 3, 'save_lightweight', true, ...
        'save_restart_history', true, 'output_stride', 1, ...
        'output_dir', out, 'output_basename', 'load_case'));
    [result, run_info] = BE2_run_periodic_case(opts);
    if ~run_info.success
        error('test_BE2_load_periodic_run_lightweight:RunFailed', ...
            'source run failed: %s.', run_info.reason);
    end
    loaded = BE2_load_periodic_run_lightweight(result.output_path);

    required = {'saved_states_light', 'history', 'summary', ...
        'options', 'params_summary', 'final_state'};
    for k = 1:numel(required)
        if ~isfield(loaded, required{k})
            error('test_BE2_load_periodic_run_lightweight:MissingField', ...
                'loaded.%s missing.', required{k});
        end
    end
    final = loaded.final_state;
    if max(abs(final.q_cur(:) - result.final_state.q_cur(:))) > 0 || ...
            max(abs(final.v_cur(:) - result.final_state.v_cur(:))) > 0 || ...
            max(abs(final.p_cur(:) - result.final_state.p_cur(:))) > 0
        error('test_BE2_load_periodic_run_lightweight:FinalMismatch', ...
            'loaded final state differs from original final state.');
    end
    if ~loaded.has_restart_history || loaded.has_heavy_closure_blocks || ...
            numel(loaded.history) ~= numel(result.history)
        error('test_BE2_load_periodic_run_lightweight:BadLoadedContent', ...
            'loaded lightweight content is incomplete or too heavy.');
    end

    diag = struct();
    diag.saved_state_count = numel(loaded.saved_states_light);
    diag.history_length = numel(loaded.history);
    diag.has_restart_history = loaded.has_restart_history;
    diag.has_heavy_closure_blocks = loaded.has_heavy_closure_blocks;
end
