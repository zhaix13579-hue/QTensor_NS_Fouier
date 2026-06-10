function diag = test_BE2_run_periodic_research_case()
%TEST_BE2_RUN_PERIODIC_RESEARCH_CASE Validate practical research runner.
    startup_be2();
    out = fullfile(tempdir, 'be2_periodic_research_case_test');
    [result, run_info, research] = run_BE2_periodic_research_case(struct( ...
        'Nx', 4, 'Ny', 4, 'dt', 1.0e-3, 'num_steps', 3, ...
        'save_lightweight', true, 'output_dir', out, ...
        'output_basename', 'research_case_test_n4', ...
        'use_step_local_closure_cache', true, ...
        'use_step_local_derivative_cache', true, ...
        'use_round53_pointwise_closure_blocks', true));

    if ~run_info.success || ~research.success
        error('test_BE2_run_periodic_research_case:RunFailed', ...
            'research runner failed: %s.', char(research.reason));
    end
    if run_info.num_steps_completed ~= 3 || research.num_steps_completed ~= 3
        error('test_BE2_run_periodic_research_case:WrongStepCount', ...
            'unexpected completed step count.');
    end
    if ~research.threshold_pass || ~research.final_state_finite
        error('test_BE2_run_periodic_research_case:BadDiagnostics', ...
            'thresholds or final-state finiteness failed.');
    end
    if research.min_q_margin <= 0 || research.max_div_after_projection > 1.0e-6
        error('test_BE2_run_periodic_research_case:ThresholdExceeded', ...
            'q margin or projection threshold failed.');
    end
    if research.production_validated || ~research.pressure_diagnostic_only
        error('test_BE2_run_periodic_research_case:BadStatusFlags', ...
            'production and pressure status flags are wrong.');
    end
    if research.uses_finite_difference_jvp || ...
            research.uses_residual_differencing_matvec
        error('test_BE2_run_periodic_research_case:ForbiddenJvpPath', ...
            'research runner must not use FD or residual-differencing JVP.');
    end
    if ~research.use_round53_pointwise_closure_blocks
        error('test_BE2_run_periodic_research_case:Round53FlagOff', ...
            'expected Round 53 pointwise closure blocks to be enabled.');
    end
    if ~final_state_finite(result)
        error('test_BE2_run_periodic_research_case:NonfiniteResult', ...
            'result final state is nonfinite.');
    end
    require_file(research.output_path, 'lightweight output');
    require_file(research.md_path, 'markdown summary');
    require_file(research.csv_path, 'csv summary');

    diag = struct();
    diag.success = research.success;
    diag.conclusion = research.conclusion;
    diag.num_steps_completed = research.num_steps_completed;
    diag.max_div_after_projection = research.max_div_after_projection;
    diag.min_q_margin = research.min_q_margin;
    diag.production_validated = research.production_validated;
    diag.pressure_diagnostic_only = research.pressure_diagnostic_only;
end

function require_file(path_value, label)
    if exist(char(path_value), 'file') ~= 2
        error('test_BE2_run_periodic_research_case:MissingFile', ...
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
