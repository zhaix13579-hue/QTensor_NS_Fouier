function diag = test_BE2_startup_transient_diagnostics()
%TEST_BE2_STARTUP_TRANSIENT_DIAGNOSTICS Compare short time windows.
    sdiag = BE2_startup_transient_diagnostics();
    if numel(sdiag.T_list) ~= 2 || any(~isfinite(sdiag.v_orders_last))
        error('test_BE2_startup_transient_diagnostics:BadOutput', ...
            'startup transient diagnostics should report two finite velocity orders.');
    end
    if isempty(sdiag.notes)
        error('test_BE2_startup_transient_diagnostics:MissingNotes', ...
            'startup transient diagnostics should include notes.');
    end

    diag = struct();
    diag.T_list = sdiag.T_list;
    diag.q_orders_last = sdiag.q_orders_last;
    diag.v_orders_last = sdiag.v_orders_last;
    diag.combined_qv_orders_last = sdiag.combined_qv_orders_last;
    diag.v_order_improvement = sdiag.v_order_improvement;
    diag.startup_transient_suspected = sdiag.startup_transient_suspected;
    diag.notes = sdiag.notes;
end
