function summary = run_BE2_round49_efficiency_display()
%RUN_BE2_ROUND49_EFFICIENCY_DISPLAY Generate Round 49 report bundle.
    opts = struct('Nx', 8, 'Ny', 8, 'num_steps', 4, ...
        'profile_runtime', true, 'profile_fine_grained', true, ...
        'save_lightweight', false);
    eq = BE2_compare_round49_optimization_on_off_equivalence(opts);
    bench = BE2_run_round49_optimization_benchmark(opts);
    display = BE2_make_round49_optimization_efficiency_display(eq, ...
        bench, opts);
    summary = BE2_round49_performance_report(eq, bench, display, opts);
    summary.eq = eq;
    summary.bench = bench;
    summary.display = display;
end
