function diag = test_BE2_velocity_reference_quality_report()
%TEST_BE2_VELOCITY_REFERENCE_QUALITY_REPORT Combined Round 22 conclusion.
    strong = BE2_stronger_reference_velocity_experiment();
    startup = BE2_compare_startup_policies_velocity();
    term = BE2_velocity_residual_term_scaling();
    qrep = BE2_velocity_reference_quality_report(strong, startup, term);
    allowed = {'velocity_appears_second_order', ...
        'velocity_below_second_order_reference_limited', ...
        'velocity_below_second_order_startup_limited', ...
        'velocity_below_second_order_projection_or_pressure_limited', ...
        'velocity_below_second_order_equation_terms_suspected', ...
        'velocity_below_second_order_unresolved'};
    if ~any(strcmp(qrep.velocity_order_conclusion, allowed))
        error('test_BE2_velocity_reference_quality_report:BadConclusion', ...
            'unexpected velocity order conclusion.');
    end
    required = {'reference_conclusion', 'startup_conclusion', ...
        'projection_conclusion', 'term_scaling_conclusion', ...
        'next_recommended_action'};
    for k = 1:numel(required)
        if ~isfield(qrep, required{k}) || isempty(qrep.(required{k}))
            error('test_BE2_velocity_reference_quality_report:MissingField', ...
                'qrep.%s is required.', required{k});
        end
    end

    diag = struct();
    diag.velocity_order_conclusion = qrep.velocity_order_conclusion;
    diag.reference_conclusion = qrep.reference_conclusion;
    diag.startup_conclusion = qrep.startup_conclusion;
    diag.term_scaling_conclusion = qrep.term_scaling_conclusion;
    diag.next_recommended_action = qrep.next_recommended_action;
end
