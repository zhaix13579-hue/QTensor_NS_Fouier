function diag = test_BE2_l2_verification_reproducibility_bundle()
%TEST_BE2_L2_VERIFICATION_REPRODUCIBILITY_BUNDLE Round 35 bundle smoke.
    opts = round35_test_opts('bundle');
    bundle = BE2_l2_verification_reproducibility_bundle(opts);
    if exist(bundle.reproducibility_markdown_path, 'file') ~= 2
        error('test_BE2_l2_verification_reproducibility_bundle:MissingBundle', ...
            'reproducibility markdown was not generated.');
    end
    txt = lower(fileread(bundle.reproducibility_markdown_path));
    required = {'startup_be2', ...
        'be2_complete_scheme_full_parameter_startup_l2_experiment', ...
        'be2_l2_verification_report_summary', ...
        'be2_export_l2_verification_tables', ...
        'run(''be2_periodic/examples/run_be2_l2_verification_n31.m'')', ...
        'not part of the default test suite'};
    for k = 1:numel(required)
        if ~contains(txt, required{k})
            error('test_BE2_l2_verification_reproducibility_bundle:MissingCommand', ...
                'bundle missing "%s".', required{k});
        end
    end
    if contains(txt, 'production-grade validation')
        error('test_BE2_l2_verification_reproducibility_bundle:ProductionClaim', ...
            'bundle must not claim production-grade validation.');
    end
    if exist(bundle.manual_n31_script, 'file') ~= 2
        error('test_BE2_l2_verification_reproducibility_bundle:BadManualPath', ...
            'manual n=31 script path does not exist.');
    end

    diag = struct();
    diag.path = bundle.reproducibility_markdown_path;
    diag.markdown_summary_path = bundle.markdown.path;
    diag.plot_csv_path = bundle.plot_data.paths.csv;
    diag.manual_n31_script = bundle.manual_n31_script;
    diag.no_production_runner = bundle.no_production_runner;
end

function opts = round35_test_opts(name)
    opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
        'l2_verification_T', 2.0e-3, 'l2_ntime_list', [2, 4, 8], ...
        'l2_export_output_dir', fullfile(tempdir, ['be2_round35_' name]));
end
