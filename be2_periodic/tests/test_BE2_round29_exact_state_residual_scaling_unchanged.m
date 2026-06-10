function diag = test_BE2_round29_exact_state_residual_scaling_unchanged()
%TEST_BE2_ROUND29_EXACT_STATE_RESIDUAL_SCALING_UNCHANGED Startup layer isolation.
    report = BE2_exact_state_truncation_residual_scaling();
    if min(report.orders.RQ_norm) < 2.8 || min(report.orders.Rv_norm) < 2.8 || ...
            min(report.orders.R_norm) < 2.8
        error('test_BE2_round29_exact_state_residual_scaling_unchanged:BadScaling', ...
            'Round 27 exact-state residual scaling changed unexpectedly.');
    end
    if any(report.projection_count ~= 0) || report.q_margin_summary.min_distance_to_lower < 0.25
        error('test_BE2_round29_exact_state_residual_scaling_unchanged:BadInteriorAudit', ...
            'exact-state scaling audit left the smooth interior regime.');
    end
    formula_diag = test_BE2_scaling_diagnostics_no_formula_change();
    if formula_diag.residual_mutation_inf ~= 0 || formula_diag.jvp_mutation_inf ~= 0
        error('test_BE2_round29_exact_state_residual_scaling_unchanged:FormulaChanged', ...
            'residual/JVP formula audit failed.');
    end

    diag = struct();
    diag.RQ_orders = report.orders.RQ_norm;
    diag.Rv_orders = report.orders.Rv_norm;
    diag.R_orders = report.orders.R_norm;
    diag.R_over_dt_orders = report.orders_over_dt.R_norm_over_dt;
    diag.projection_count = report.projection_count;
    diag.min_q_distance_to_lower = report.q_margin_summary.min_distance_to_lower;
    diag.scaling_conclusion = report.scaling_conclusion;
    diag.residual_mutation_inf = formula_diag.residual_mutation_inf;
    diag.jvp_mutation_inf = formula_diag.jvp_mutation_inf;
end
