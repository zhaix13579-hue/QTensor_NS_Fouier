function diag = test_BE2_compare_cache_on_off_equivalence()
%TEST_BE2_COMPARE_CACHE_ON_OFF_EQUIVALENCE Round 46 cache equivalence.
    out = fullfile(tempdir, 'be2_round46_cache_equivalence');
    eq = BE2_compare_cache_on_off_equivalence(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 3, 'export_dir', out));
    if ~eq.success || eq.q_l2 > eq.tolerance || ...
            eq.v_l2 > eq.tolerance || ...
            eq.combined_qv_l2 > eq.tolerance || ...
            ~eq.pressure_diagnostic_only || eq.production_validated || ...
            eq.use_safe_cache_default || eq.use_preallocation_buffers_default
        error('test_BE2_compare_cache_on_off_equivalence:Failed', ...
            'cache equivalence or policy flags failed.');
    end

    diag = struct();
    diag.success = eq.success;
    diag.reason = eq.reason;
    diag.q_l2 = eq.q_l2;
    diag.v_l2 = eq.v_l2;
    diag.combined_qv_l2 = eq.combined_qv_l2;
    diag.p_zero_mean_l2 = eq.p_zero_mean_l2;
    diag.pressure_diagnostic_only = eq.pressure_diagnostic_only;
end
