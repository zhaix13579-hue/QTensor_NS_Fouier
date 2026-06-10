function diag = test_BE2_make_l2_verification_latex_tables()
%TEST_BE2_MAKE_L2_VERIFICATION_LATEX_TABLES Round 35 LaTeX smoke.
    opts = round35_test_opts('latex');
    report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
    exports = BE2_export_l2_verification_tables(report, opts);
    tex = BE2_make_l2_verification_latex_tables(report, exports, opts);
    paths = struct2cell(tex.paths);
    for k = 1:numel(paths)
        if exist(paths{k}, 'file') ~= 2
            error('test_BE2_make_l2_verification_latex_tables:MissingTex', ...
                'missing %s.', paths{k});
        end
    end
    primary = lower(fileread(tex.paths.primary_orders));
    acceptance = lower(fileread(tex.paths.acceptance));
    pressure = lower(fileread(tex.paths.pressure_diagnostics));
    if ~contains(primary, 'combined') || ~contains(acceptance, 'primary l2')
        error('test_BE2_make_l2_verification_latex_tables:MissingPrimaryContent', ...
            'primary LaTeX content is incomplete.');
    end
    if contains(primary, 'pressure pass') || contains(primary, 'p_zero')
        error('test_BE2_make_l2_verification_latex_tables:PressurePassInPrimary', ...
            'primary LaTeX table must not include pressure pass/fail.');
    end
    if ~contains(pressure, 'diagnostics only')
        error('test_BE2_make_l2_verification_latex_tables:PressurePolicy', ...
            'pressure table must be diagnostic-only.');
    end

    diag = struct();
    diag.primary_orders_path = tex.paths.primary_orders;
    diag.acceptance_path = tex.paths.acceptance;
    diag.pressure_diagnostics_path = tex.paths.pressure_diagnostics;
    diag.pressure_diagnostic_only = tex.pressure_diagnostic_only;
end

function opts = round35_test_opts(name)
    opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
        'l2_verification_T', 2.0e-3, 'l2_ntime_list', [2, 4, 8], ...
        'l2_export_output_dir', fullfile(tempdir, ['be2_round35_' name]));
end
