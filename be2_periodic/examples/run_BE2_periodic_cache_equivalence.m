function eq = run_BE2_periodic_cache_equivalence()
%RUN_BE2_PERIODIC_CACHE_EQUIVALENCE Round 46 cache equivalence check.
    startup_be2();
    eq = BE2_compare_cache_on_off_equivalence(struct( ...
        'Nx', 4, 'Ny', 4, 'num_steps', 3, ...
        'initial_case', 'case_03_mixed_qv_smooth'));
end
