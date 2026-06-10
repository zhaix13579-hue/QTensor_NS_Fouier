function diag = test_BE2_reference_refinement_diagnostics()
%TEST_BE2_REFERENCE_REFINEMENT_DIAGNOSTICS Reference-strength comparison.
    rdiag = BE2_reference_refinement_diagnostics();
    if numel(rdiag.dt_ref_values) ~= 2 || any(~isfinite(rdiag.v_orders_last))
        error('test_BE2_reference_refinement_diagnostics:BadOutput', ...
            'reference refinement diagnostics should report two finite velocity orders.');
    end
    if rdiag.dt_ref_values(2) >= rdiag.dt_ref_values(1)
        error('test_BE2_reference_refinement_diagnostics:BadRefOrder', ...
            'second reference should be finer.');
    end
    if isempty(rdiag.notes)
        error('test_BE2_reference_refinement_diagnostics:MissingNotes', ...
            'reference refinement diagnostics should include notes.');
    end

    diag = struct();
    diag.dt_ref_values = rdiag.dt_ref_values;
    diag.q_orders_last = rdiag.q_orders_last;
    diag.v_orders_last = rdiag.v_orders_last;
    diag.v_order_difference = rdiag.v_order_difference;
    diag.reference_sensitivity_detected = rdiag.reference_sensitivity_detected;
    diag.notes = rdiag.notes;
end
