function diag = test_BE2_batch_export_periodic_history()
%TEST_BE2_BATCH_EXPORT_PERIODIC_HISTORY Round 47 batch export smoke.
    out = fullfile(tempdir, 'be2_round47_batch_export');
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 2, 'save_lightweight', false, 'use_batch_export', true, ...
        'diagnostic_sampling_stride', 2, 'output_dir', out, ...
        'output_basename', 'batch_export_test'));
    [result, run_info] = BE2_run_periodic_case(opts);
    exports = BE2_batch_export_periodic_history(result, run_info, opts);
    fail_info = run_info;
    fail_info.success = false;
    fail_info.reason = 'manual_incomplete_for_export_test';
    fail_exports = BE2_batch_export_periodic_history(result, fail_info, ...
        setfield(opts, 'output_basename', 'batch_export_failed_test')); %#ok<SFLD>
    if exist(exports.output_path, 'file') ~= 2 || ...
            exports.has_heavy_closure_blocks || ...
            ~exports.pressure_diagnostic_only || ...
            ~strcmp(fail_exports.reason, fail_info.reason)
        error('test_BE2_batch_export_periodic_history:Failed', ...
            'batch export did not satisfy policy.');
    end

    diag = struct();
    diag.output_exists = exist(exports.output_path, 'file') == 2;
    diag.history_count = exports.history_count;
    diag.sampled_history_count = exports.sampled_history_count;
    diag.has_heavy_closure_blocks = exports.has_heavy_closure_blocks;
    diag.pressure_diagnostic_only = exports.pressure_diagnostic_only;
end
