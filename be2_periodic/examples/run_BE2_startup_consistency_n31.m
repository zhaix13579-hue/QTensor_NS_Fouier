% Manual experiment script, not a production trajectory runner.
% Round 32 optional n=31 startup consistency checks.
startup_be2();

common = struct('Nx', 31, 'Ny', 31, ...
    'ntime_list', [2, 4, 8, 16], ...
    'ntime_T', 4.0e-5, ...
    'startup_audit_dt_list', [1.0e-3, 5.0e-4, 2.5e-4]);

startup_current = BE2_startup_one_step_error_audit(merge_structs(common, ...
    struct('startup_parameter_regime', 'current')));
startup_normalized = BE2_startup_one_step_error_audit(merge_structs(common, ...
    struct('startup_parameter_regime', 'normalized')));

cmp = BE2_compare_startup_parameter_regimes(merge_structs(common, ...
    struct('parameter_compare_Nx', 31, 'parameter_compare_Ny', 31, ...
    'parameter_compare_T', 4.0e-5, ...
    'parameter_compare_ntime_list', [2, 4, 8, 16])));

disp(BE2_startup_consistency_report_summary(startup_current));
disp(BE2_startup_consistency_report_summary(startup_normalized));
disp(BE2_startup_consistency_report_summary(cmp));

function out = merge_structs(a, b)
    out = a;
    names = fieldnames(b);
    for k = 1:numel(names)
        out.(names{k}) = b.(names{k});
    end
end
