function diag = test_BE2_make_l2_verification_plot_data()
%TEST_BE2_MAKE_L2_VERIFICATION_PLOT_DATA Round 35 plot-data smoke.
    opts = round35_test_opts('plot_data');
    report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
    exports = BE2_export_l2_verification_tables(report, opts);
    plot_data = BE2_make_l2_verification_plot_data(report, exports, opts);
    if exist(plot_data.paths.mat, 'file') ~= 2 || ...
            exist(plot_data.paths.csv, 'file') ~= 2
        error('test_BE2_make_l2_verification_plot_data:MissingPlotData', ...
            'plot data MAT/CSV files were not generated.');
    end
    T = plot_data.primary_plot_data;
    required = {'case_name', 'dt', 'q_l2', 'v_l2', 'vtilde_l2', ...
        'combined_qv_l2', 'reference_slope_dt2'};
    names = T.Properties.VariableNames;
    for k = 1:numel(required)
        if ~any(strcmp(names, required{k}))
            error('test_BE2_make_l2_verification_plot_data:MissingColumn', ...
                'plot data missing %s.', required{k});
        end
    end
    if any(contains(names, 'p_')) || any(contains(names, 'gradp'))
        error('test_BE2_make_l2_verification_plot_data:PressureInPrimaryPlotData', ...
            'pressure must be excluded from primary plot data.');
    end
    values = [T.dt; T.q_l2; T.v_l2; T.vtilde_l2; T.combined_qv_l2; ...
        T.reference_slope_dt2];
    if any(~isfinite(values))
        error('test_BE2_make_l2_verification_plot_data:NonfiniteData', ...
            'plot data contains nonfinite primary fields.');
    end

    diag = struct();
    diag.rows = height(T);
    diag.csv_path = plot_data.paths.csv;
    diag.mat_path = plot_data.paths.mat;
    diag.pressure_excluded = plot_data.pressure_excluded_from_primary_plot_data;
end

function opts = round35_test_opts(name)
    opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
        'l2_verification_T', 2.0e-3, 'l2_ntime_list', [2, 4, 8], ...
        'l2_export_output_dir', fullfile(tempdir, ['be2_round35_' name]));
end
