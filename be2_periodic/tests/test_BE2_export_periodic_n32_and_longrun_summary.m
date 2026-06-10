function diag = test_BE2_export_periodic_n32_and_longrun_summary()
%TEST_BE2_EXPORT_PERIODIC_N32_AND_LONGRUN_SUMMARY Round 42 export helper.
    out = fullfile(tempdir, 'be2_round42_export');
    case32 = BE2_run_periodic_n32_archive_case(struct('run_manual', false));
    long2 = synthetic_long2();
    exports = BE2_export_periodic_n32_and_longrun_summary(case32, long2, ...
        struct('export_dir', out));
    paths = {exports.n32_summary_csv_path, exports.n32_summary_md_path, ...
        exports.extended_longrun_summary_csv_path, ...
        exports.extended_longrun_summary_md_path, ...
        exports.combined_round42_summary_csv_path, ...
        exports.combined_round42_summary_md_path};
    for k = 1:numel(paths)
        if exist(paths{k}, 'file') ~= 2
            error('test_BE2_export_periodic_n32_and_longrun_summary:MissingFile', ...
                'missing %s.', paths{k});
        end
    end
    csv_txt = fileread(exports.combined_round42_summary_csv_path);
    required_cols = {'case_name', 'Nx', 'Ny', 'num_steps_requested', ...
        'num_steps_completed', 'success', 'reason', 'conclusion', ...
        'runtime_total', 'max_div_after_projection', 'min_q_margin', ...
        'max_closure_iter', 'max_closure_grad_norm', ...
        'closure_failure_count', 'newton_failure_count', ...
        'max_newton_iterations', 'max_gmres_iterations', ...
        'threshold_pass'};
    for k = 1:numel(required_cols)
        if ~contains(csv_txt, required_cols{k})
            error('test_BE2_export_periodic_n32_and_longrun_summary:MissingColumn', ...
                'missing %s.', required_cols{k});
        end
    end
    md_txt = lower(fileread(exports.n32_summary_md_path));
    if ~contains(md_txt, 'not_run_manual_only') || ...
            contains(lower(csv_txt), 'krylov vectors saved')
        error('test_BE2_export_periodic_n32_and_longrun_summary:BadExport', ...
            'incomplete reason or export boundary is incorrect.');
    end
    if ~exports.pressure_diagnostic_only || exports.saved_heavy_blocks
        error('test_BE2_export_periodic_n32_and_longrun_summary:BadPolicy', ...
            'export policy fields are incorrect.');
    end

    diag = struct();
    diag.combined_csv_exists = exist( ...
        exports.combined_round42_summary_csv_path, 'file') == 2;
    diag.combined_md_exists = exist( ...
        exports.combined_round42_summary_md_path, 'file') == 2;
    diag.pressure_diagnostic_only = exports.pressure_diagnostic_only;
    diag.saved_heavy_blocks = exports.saved_heavy_blocks;
end

function long2 = synthetic_long2()
    long2 = struct();
    long2.case_name = "round42_extended_bounded_long";
    long2.Nx = 4;
    long2.Ny = 4;
    long2.num_steps_requested = 3;
    long2.num_steps_completed = 3;
    long2.success = true;
    long2.reason = "completed";
    long2.conclusion = "extended_bounded_long_run_passed";
    long2.runtime_total = 1;
    long2.max_div_after_projection = 1.0e-7;
    long2.min_q_margin = 0.3;
    long2.max_closure_iter = 8;
    long2.max_closure_grad_norm = 1.0e-7;
    long2.closure_failure_count = 0;
    long2.newton_failure_count = 0;
    long2.max_newton_iterations = 2;
    long2.max_gmres_iterations = 8;
    long2.threshold_pass = true;
end
