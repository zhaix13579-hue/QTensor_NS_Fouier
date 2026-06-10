function diag = test_BE2_export_l2_verification_tables()
%TEST_BE2_EXPORT_L2_VERIFICATION_TABLES Round 35 table export smoke.
    opts = round35_test_opts('export_tables');
    report = BE2_complete_scheme_full_parameter_startup_L2_experiment(opts);
    exports = BE2_export_l2_verification_tables(report, opts);

    required = {'primary_error_table', 'primary_order_table', ...
        'acceptance_table', 'pressure_diagnostic_table', ...
        'solver_diagnostic_table'};
    for k = 1:numel(required)
        if ~isfield(exports, required{k}) || isempty(exports.(required{k}))
            error('test_BE2_export_l2_verification_tables:MissingTable', ...
                'missing %s.', required{k});
        end
    end
    path_fields = fieldnames(exports.paths);
    for k = 1:numel(path_fields)
        if exist(exports.paths.(path_fields{k}), 'file') ~= 2
            error('test_BE2_export_l2_verification_tables:MissingExportPath', ...
                'missing exported path %s.', exports.paths.(path_fields{k}));
        end
    end

    primary_names = exports.primary_error_table.Properties.VariableNames;
    if any(contains(primary_names, 'p_')) || any(contains(primary_names, 'gradp'))
        error('test_BE2_export_l2_verification_tables:PressureInPrimary', ...
            'pressure must be excluded from primary L2 tables.');
    end
    q = exports.primary_error_table.q_l2;
    v = exports.primary_error_table.v_l2;
    combined = exports.primary_error_table.combined_qv_l2;
    if any(~isfinite([q; v; exports.primary_error_table.vtilde_l2; combined]))
        error('test_BE2_export_l2_verification_tables:NonfinitePrimary', ...
            'primary L2 table contains nonfinite fields.');
    end
    if max(abs(combined - sqrt(q.^2 + v.^2))) > 1.0e-14
        error('test_BE2_export_l2_verification_tables:BadCombined', ...
            'combined_qv_l2 must be sqrt(q_l2^2 + v_l2^2).');
    end
    if ~all(exports.pressure_diagnostic_table.diagnostic_only)
        error('test_BE2_export_l2_verification_tables:PressurePolicy', ...
            'pressure table must be diagnostic-only.');
    end

    diag = struct();
    diag.primary_error_rows = height(exports.primary_error_table);
    diag.primary_order_rows = height(exports.primary_order_table);
    diag.acceptance_rows = height(exports.acceptance_table);
    diag.pressure_rows = height(exports.pressure_diagnostic_table);
    diag.path_count = numel(path_fields);
    diag.pressure_diagnostic_only = exports.pressure_diagnostic_only;
end

function opts = round35_test_opts(name)
    opts = struct('l2_verification_Nx', 4, 'l2_verification_Ny', 4, ...
        'l2_verification_T', 2.0e-3, 'l2_ntime_list', [2, 4, 8], ...
        'l2_export_output_dir', fullfile(tempdir, ['be2_round35_' name]));
end
