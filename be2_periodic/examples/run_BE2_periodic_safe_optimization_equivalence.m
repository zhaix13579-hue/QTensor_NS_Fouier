function eq = run_BE2_periodic_safe_optimization_equivalence()
%RUN_BE2_PERIODIC_SAFE_OPTIMIZATION_EQUIVALENCE Round 47 formal equivalence.
    startup_be2();
    eq = BE2_compare_safe_optimization_on_off_equivalence(struct( ...
        'Nx', 8, 'Ny', 8, 'num_steps', 4, ...
        'initial_case', 'case_03_mixed_qv_smooth'));
end
