function diag = test_BE2_export_periodic_run_history()
%TEST_BE2_EXPORT_PERIODIC_RUN_HISTORY Round 38 CSV/Markdown export.
    out = fullfile(tempdir, 'be2_round38_export');
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 3, 'save_lightweight', false, 'export_dir', out));
    [result, run_info] = BE2_run_periodic_case(opts);
    if ~run_info.success
        error('test_BE2_export_periodic_run_history:RunFailed', ...
            'source run failed: %s.', run_info.reason);
    end
    exports = BE2_export_periodic_run_history(result, run_info, opts);

    paths = {exports.history_csv_path, exports.history_md_path, ...
        exports.run_info_md_path};
    for k = 1:numel(paths)
        if exist(paths{k}, 'file') ~= 2
            error('test_BE2_export_periodic_run_history:MissingExport', ...
                'missing export %s.', paths{k});
        end
    end

    csv_txt = fileread(exports.history_csv_path);
    md_txt = fileread(exports.history_md_path);
    run_txt = fileread(exports.run_info_md_path);
    required = {'step', 'time', 'newton_iterations', 'gmres_iterations', ...
        'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'q_margin_min', ...
        'qbar_projection_count', 'div_after_projection', 'pressure_mean', ...
        'closure_max_iter', 'closure_max_grad_norm', 'closure_reset_count', ...
        'closure_failure_count', 'closure_line_search_failure_count', ...
        'runtime'};
    for k = 1:numel(required)
        if ~contains(csv_txt, required{k}) || ~contains(md_txt, required{k})
            error('test_BE2_export_periodic_run_history:MissingField', ...
                'export missing %s.', required{k});
        end
    end
    if ~contains(lower(md_txt), 'pressure is diagnostic-only') || ...
            ~contains(lower(run_txt), 'pressure is diagnostic-only')
        error('test_BE2_export_periodic_run_history:PressurePolicyMissing', ...
            'exports must mark pressure diagnostic-only.');
    end
    forbidden = {'closure_heavy_blocks', 'gmres krylov', 'dense jvp'};
    joined = lower([csv_txt sprintf('\n') md_txt sprintf('\n') run_txt]);
    for k = 1:numel(forbidden)
        if contains(joined, forbidden{k})
            error('test_BE2_export_periodic_run_history:HeavyExport', ...
                'export includes forbidden text %s.', forbidden{k});
        end
    end

    diag = struct();
    diag.history_rows = numel(result.history);
    diag.history_csv_exists = exist(exports.history_csv_path, 'file') == 2;
    diag.history_md_exists = exist(exports.history_md_path, 'file') == 2;
    diag.run_info_md_exists = exist(exports.run_info_md_path, 'file') == 2;
    diag.pressure_diagnostic_only = exports.pressure_diagnostic_only;
end
