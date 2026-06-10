function diag = test_BE2_export_bounded_smoke_suite_per_case()
%TEST_BE2_EXPORT_BOUNDED_SMOKE_SUITE_PER_CASE Round 39 per-case export.
    out = fullfile(tempdir, 'be2_round39_per_case_export');
    suite = struct();
    suite.cases = test_cases();
    exports = BE2_export_bounded_smoke_suite_per_case(suite, struct( ...
        'export_dir', out, 'save_lightweight', false));

    expected = {'case_A_history.csv', 'case_A_run_info.md', ...
        'case_B_history.csv', 'case_B_run_info.md', ...
        'case_C_history.csv', 'case_C_run_info.md', ...
        'bounded_smoke_summary.csv', 'bounded_smoke_summary.md'};
    for k = 1:numel(expected)
        path = fullfile(exports.export_dir, expected{k});
        if exist(path, 'file') ~= 2
            error('test_BE2_export_bounded_smoke_suite_per_case:MissingFile', ...
                'missing export %s.', path);
        end
    end

    summary_txt = fileread(exports.summary_csv_path);
    required_columns = {'case_name', 'Nx', 'Ny', 'num_steps', ...
        'initial_case', 'success', 'reason', 'max_div_after_projection', ...
        'min_q_margin', 'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', 'runtime_total', ...
        'threshold_pass'};
    for k = 1:numel(required_columns)
        if ~contains(summary_txt, required_columns{k})
            error('test_BE2_export_bounded_smoke_suite_per_case:MissingColumn', ...
                'summary missing %s.', required_columns{k});
        end
    end

    run_txt = lower(fileread(fullfile(exports.export_dir, ...
        'case_A_run_info.md')));
    if ~contains(run_txt, 'pressure is diagnostic-only') || ...
            ~exports.pressure_diagnostic_only || exports.saved_heavy_blocks
        error('test_BE2_export_bounded_smoke_suite_per_case:BadPolicy', ...
            'pressure/export boundary not recorded.');
    end

    diag = struct();
    diag.case_export_count = numel(exports.case_exports);
    diag.summary_csv_exists = exist(exports.summary_csv_path, 'file') == 2;
    diag.summary_md_exists = exist(exports.summary_md_path, 'file') == 2;
    diag.pressure_diagnostic_only = exports.pressure_diagnostic_only;
    diag.saved_heavy_blocks = exports.saved_heavy_blocks;
end

function cases = test_cases()
    cases = repmat(struct('name', "", 'Nx', 4, 'Ny', 4, ...
        'num_steps', 2, 'initial_case', ""), 3, 1);
    cases(1).name = "case_A_n4_near_isotropic";
    cases(1).initial_case = "case_01_near_isotropic_smooth";
    cases(2).name = "case_B_n4_mixed";
    cases(2).initial_case = "case_03_mixed_qv_smooth";
    cases(3).name = "case_C_n4_velocity_vortex";
    cases(3).initial_case = "case_02_velocity_vortex_smooth";
end
