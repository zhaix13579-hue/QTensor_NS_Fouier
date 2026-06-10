function diag = test_BE2_periodic_closure_newton_stress_suite()
%TEST_BE2_PERIODIC_CLOSURE_NEWTON_STRESS_SUITE Round 40 stress suite.
    stress = BE2_periodic_closure_newton_stress_suite(struct('Nx', 4, ...
        'Ny', 4, 'num_steps', 2, 'save_lightweight', false));

    required = {'cases', 'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_reset_count', 'closure_line_search_failure_count', ...
        'closure_failure_count', 'newton_failure_count', 'min_q_margin', ...
        'max_div_after_projection', 'conclusion'};
    require_fields(stress, required);
    legal = ["bounded_stress_suite_passed", ...
        "closure_near_failure_detected", "newton_near_failure_detected", ...
        "stress_case_failed", "unresolved"];
    if ~any(strcmp(string(stress.conclusion), legal))
        error('test_BE2_periodic_closure_newton_stress_suite:IllegalConclusion', ...
            'illegal stress conclusion.');
    end
    if ~all([stress.cases.q_admissible])
        error('test_BE2_periodic_closure_newton_stress_suite:BadQ', ...
            'stress cases must keep q admissibility explicit.');
    end
    if stress.closure_failure_count ~= 0 || stress.newton_failure_count ~= 0
        error('test_BE2_periodic_closure_newton_stress_suite:SilentFailure', ...
            'stress suite detected closure/Newton failure.');
    end
    if stress.conclusion ~= "bounded_stress_suite_passed"
        error('test_BE2_periodic_closure_newton_stress_suite:UnexpectedConclusion', ...
            'bounded stress suite should pass in default setting.');
    end

    diag = struct();
    diag.case_count = numel(stress.cases);
    diag.conclusion = stress.conclusion;
    diag.max_closure_iter = stress.max_closure_iter;
    diag.max_closure_grad_norm = stress.max_closure_grad_norm;
    diag.closure_reset_count = stress.closure_reset_count;
    diag.closure_line_search_failure_count = ...
        stress.closure_line_search_failure_count;
    diag.min_q_margin = stress.min_q_margin;
    diag.max_div_after_projection = stress.max_div_after_projection;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_periodic_closure_newton_stress_suite:MissingField', ...
                'missing %s.', names{k});
        end
    end
end
