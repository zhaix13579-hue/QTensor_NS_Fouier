function diag = test_BE2_compare_profile_on_off_equivalence()
%TEST_BE2_COMPARE_PROFILE_ON_OFF_EQUIVALENCE Round 45 equivalence smoke.
    out = fullfile(tempdir, 'be2_round45_equivalence');
    eq = BE2_compare_profile_on_off_equivalence(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 3, 'export_dir', out));
    if ~eq.success || eq.q_l2 > eq.tolerance || eq.v_l2 > eq.tolerance || ...
            eq.combined_qv_l2 > eq.tolerance || ~eq.pressure_diagnostic_only || ...
            eq.production_validated
        error('test_BE2_compare_profile_on_off_equivalence:Failed', ...
            'profile on/off equivalence failed.');
    end
    if exist(eq.summary_path, 'file') ~= 2
        error('test_BE2_compare_profile_on_off_equivalence:MissingReport', ...
            'equivalence report missing.');
    end

    diag = struct();
    diag.success = eq.success;
    diag.q_l2 = eq.q_l2;
    diag.v_l2 = eq.v_l2;
    diag.combined_qv_l2 = eq.combined_qv_l2;
    diag.p_zero_mean_l2 = eq.p_zero_mean_l2;
end
