function diag = test_BE2_run_periodic_bounded_n16_case_smoke()
%TEST_BE2_RUN_PERIODIC_BOUNDED_N16_CASE_SMOKE Round 39 n=16 smoke.
    out = fullfile(tempdir, 'be2_round39_n16_smoke');
    case16 = BE2_run_periodic_bounded_n16_case(struct('Nx', 16, 'Ny', 16, ...
        'num_steps', 2, 'save_lightweight', true, 'output_dir', out, ...
        'output_basename', 'n16_smoke'));

    required = {'success', 'reason', 'conclusion', 'num_steps_completed', ...
        'max_div_after_projection', 'min_q_margin', 'max_closure_iter', ...
        'max_closure_grad_norm', 'closure_failure_count', ...
        'newton_failure_count', 'runtime_total', 'threshold_check'};
    require_fields(case16, required);

    legal = ["bounded_n16_smoke_passed", "bounded_n16_smoke_failed", ...
        "closure_failure_detected", "newton_failure_detected", ...
        "projection_threshold_exceeded", "q_margin_threshold_exceeded", ...
        "runtime_too_high", "unresolved"];
    if ~any(strcmp(string(case16.conclusion), legal))
        error('test_BE2_run_periodic_bounded_n16_case_smoke:IllegalConclusion', ...
            'illegal n16 conclusion.');
    end
    if case16.conclusion ~= "bounded_n16_smoke_passed"
        error('test_BE2_run_periodic_bounded_n16_case_smoke:UnexpectedFailure', ...
            'n16 short smoke did not pass: %s.', case16.conclusion);
    end
    if ~case16.success || case16.num_steps_completed ~= 2 || ...
            ~case16.final_state_finite || ~case16.threshold_check.pass
        error('test_BE2_run_periodic_bounded_n16_case_smoke:BadDiagnostics', ...
            'n16 short smoke diagnostics did not pass.');
    end
    if ~isfinite(case16.runtime_total) || case16.runtime_total < 0
        error('test_BE2_run_periodic_bounded_n16_case_smoke:BadRuntime', ...
            'runtime must be finite and nonnegative.');
    end

    diag = struct();
    diag.success = case16.success;
    diag.conclusion = case16.conclusion;
    diag.num_steps_completed = case16.num_steps_completed;
    diag.max_div_after_projection = case16.max_div_after_projection;
    diag.min_q_margin = case16.min_q_margin;
    diag.max_closure_iter = case16.max_closure_iter;
    diag.max_closure_grad_norm = case16.max_closure_grad_norm;
    diag.runtime_total = case16.runtime_total;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_run_periodic_bounded_n16_case_smoke:MissingField', ...
                'missing %s.', names{k});
        end
    end
end
