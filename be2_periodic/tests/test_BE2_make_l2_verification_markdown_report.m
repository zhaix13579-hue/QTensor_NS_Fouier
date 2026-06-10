function diag = test_BE2_make_l2_verification_markdown_report()
%TEST_BE2_MAKE_L2_VERIFICATION_MARKDOWN_REPORT Round 35 Markdown smoke.
    opts = round35_test_opts('markdown');
    report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
    exports = BE2_export_l2_verification_tables(report, opts);
    md = BE2_make_l2_verification_markdown_report(report, exports, opts);
    if exist(md.path, 'file') ~= 2
        error('test_BE2_make_l2_verification_markdown_report:MissingMarkdown', ...
            'markdown report was not generated.');
    end
    txt = lower(fileread(md.path));
    required = {'second-order temporal accuracy in the l2 norm', ...
        'pressure diagnostic-only policy', 'combined_qv_l2'};
    for k = 1:numel(required)
        if ~contains(txt, required{k})
            error('test_BE2_make_l2_verification_markdown_report:MissingContent', ...
                'markdown missing "%s".', required{k});
        end
    end
    forbidden = {'pressure is second order', ...
        'production-grade validation is complete', 'all norms are second order'};
    for k = 1:numel(forbidden)
        if contains(txt, forbidden{k})
            error('test_BE2_make_l2_verification_markdown_report:ForbiddenClaim', ...
                'markdown contains forbidden claim "%s".', forbidden{k});
        end
    end

    diag = struct();
    diag.path = md.path;
    diag.bytes = numel(md.text);
    diag.pressure_diagnostic_only = md.pressure_diagnostic_only;
    diag.no_production_claim = md.no_production_claim;
end

function opts = round35_test_opts(name)
    opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
        'l2_verification_T', 2.0e-3, 'l2_ntime_list', [2, 4, 8], ...
        'l2_export_output_dir', fullfile(tempdir, ['be2_round35_' name]));
end
