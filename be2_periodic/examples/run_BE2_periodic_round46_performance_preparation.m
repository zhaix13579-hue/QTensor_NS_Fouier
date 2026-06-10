function summary = run_BE2_periodic_round46_performance_preparation()
%RUN_BE2_PERIODIC_ROUND46_PERFORMANCE_PREPARATION Round 46 report bundle.
    startup_be2();
    report = run_BE2_periodic_jvp_gmres_audit_case();
    summary = report.summary_paths;
    save(fullfile('reports', 'round46_results.mat'), 'report', 'summary');
end
