function diag = test_BE2_stronger_reference_velocity_experiment()
%TEST_BE2_STRONGER_REFERENCE_VELOCITY_EXPERIMENT Reference strength smoke check.
    report = BE2_stronger_reference_velocity_experiment();
    allowed = {'reference_still_too_weak', 'reference_sufficient_for_smoke', ...
        'non_informative_machine_precision', 'unresolved'};
    if ~any(strcmp(report.reference_quality_conclusion, allowed))
        error('test_BE2_stronger_reference_velocity_experiment:BadConclusion', ...
            'unexpected reference quality conclusion.');
    end
    if numel(report.dt_ref_list) ~= 3 || ...
            max(abs(report.dt_ref_list - [min(report.dt_list)/2, ...
            min(report.dt_list)/4, min(report.dt_list)/8])) > 1.0e-20
        error('test_BE2_stronger_reference_velocity_experiment:BadRefs', ...
            'dt_ref list is not the required /2,/4,/8 sequence.');
    end
    vals = [report.v_orders_by_reference(:); report.q_orders_by_reference(:); ...
        report.v_order_variation; report.q_order_variation];
    if any(~isfinite(vals))
        error('test_BE2_stronger_reference_velocity_experiment:NonFinite', ...
            'strong reference report contains nonfinite order diagnostics.');
    end

    diag = struct();
    diag.dt_list = report.dt_list;
    diag.dt_ref_list = report.dt_ref_list;
    diag.v_order_last_by_reference = report.v_order_last_by_reference;
    diag.q_order_last_by_reference = report.q_order_last_by_reference;
    diag.v_order_variation = report.v_order_variation;
    diag.q_order_variation = report.q_order_variation;
    diag.reference_quality_conclusion = report.reference_quality_conclusion;
    diag.v_machine_precision_plateau = report.v_machine_precision_plateau;
    diag.q_machine_precision_plateau = report.q_machine_precision_plateau;
end
