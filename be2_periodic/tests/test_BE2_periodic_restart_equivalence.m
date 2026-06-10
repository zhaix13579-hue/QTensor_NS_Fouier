function diag = test_BE2_periodic_restart_equivalence()
%TEST_BE2_PERIODIC_RESTART_EQUIVALENCE Round 39 restart reproducibility.
    out = fullfile(tempdir, 'be2_round39_restart_equivalence_test');
    eq = BE2_periodic_restart_equivalence_test(struct('Nx', 4, 'Ny', 4, ...
        'num_steps_total', 6, 'split_step', 3, 'tolerance', 1.0e-10, ...
        'output_dir', out, 'output_basename', 'restart_equivalence_seed'));

    if ~eq.uninterrupted_success || ~eq.split_success || ~eq.restart_success
        error('test_BE2_periodic_restart_equivalence:RunFailed', ...
            'restart equivalence prerequisite run failed: %s.', eq.reason);
    end
    if ~eq.success
        error('test_BE2_periodic_restart_equivalence:Mismatch', ...
            'restart equivalence failed: q %.3g, v %.3g, combined %.3g.', ...
            eq.q_l2, eq.v_l2, eq.combined_qv_l2);
    end
    if eq.final_step_full ~= 6 || eq.final_step_restart ~= 6
        error('test_BE2_periodic_restart_equivalence:BadFinalStep', ...
            'final steps must both equal 6.');
    end
    if ~eq.pressure_diagnostic_only || ~isfinite(eq.p_zero_mean_l2)
        error('test_BE2_periodic_restart_equivalence:PressurePolicy', ...
            'pressure diagnostic must be reported separately.');
    end

    diag = struct();
    diag.q_l2 = eq.q_l2;
    diag.v_l2 = eq.v_l2;
    diag.combined_qv_l2 = eq.combined_qv_l2;
    diag.p_zero_mean_l2 = eq.p_zero_mean_l2;
    diag.final_step_full = eq.final_step_full;
    diag.final_step_restart = eq.final_step_restart;
    diag.success = eq.success;
    diag.reason = eq.reason;
end
