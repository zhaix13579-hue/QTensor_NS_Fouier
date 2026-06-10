function diag = test_BE2_periodic_compact_parameter_sweep()
%TEST_BE2_PERIODIC_COMPACT_PARAMETER_SWEEP Round 40 bounded sweep.
    sweep = BE2_periodic_compact_parameter_sweep(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 2, 'save_lightweight', false));

    required = {'cases', 'success_flags', 'reasons', ...
        'max_div_after_projection', 'min_q_margin', 'max_closure_iter', ...
        'max_closure_grad_norm', 'closure_failure_count', ...
        'newton_failure_count', 'runtime_total', 'conclusion'};
    require_fields(sweep, required);
    if numel(sweep.cases) < 3
        error('test_BE2_periodic_compact_parameter_sweep:TooFewCases', ...
            'compact sweep must include baseline and variants.');
    end
    legal = ["compact_parameter_sweep_passed", "some_parameter_cases_failed", ...
        "closure_failure_detected", "newton_failure_detected", ...
        "projection_threshold_exceeded", "q_margin_threshold_exceeded", ...
        "unresolved"];
    if ~any(strcmp(string(sweep.conclusion), legal))
        error('test_BE2_periodic_compact_parameter_sweep:IllegalConclusion', ...
            'illegal sweep conclusion.');
    end
    numeric_fields = {'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', 'runtime_total'};
    for k = 1:numel(numeric_fields)
        value = sweep.(numeric_fields{k});
        if ~isfinite(value)
            error('test_BE2_periodic_compact_parameter_sweep:NonFinite', ...
                'sweep.%s must be finite.', numeric_fields{k});
        end
    end
    if sweep.conclusion ~= "compact_parameter_sweep_passed"
        error('test_BE2_periodic_compact_parameter_sweep:UnexpectedFailure', ...
            'compact sweep should pass in default bounded setting.');
    end

    diag = struct();
    diag.case_count = numel(sweep.cases);
    diag.conclusion = sweep.conclusion;
    diag.max_div_after_projection = sweep.max_div_after_projection;
    diag.min_q_margin = sweep.min_q_margin;
    diag.max_closure_iter = sweep.max_closure_iter;
    diag.max_closure_grad_norm = sweep.max_closure_grad_norm;
    diag.runtime_total = sweep.runtime_total;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_periodic_compact_parameter_sweep:MissingField', ...
                'missing %s.', names{k});
        end
    end
end
