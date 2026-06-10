function maturity = BE2_periodic_solver_maturity_summary(opts)
%BE2_PERIODIC_SOLVER_MATURITY_SUMMARY Round 38 maturity map.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    maturity = struct();
    maturity.component_residual = "verified";
    maturity.component_jvp = "verified";
    maturity.component_startup = "L2_verified";
    maturity.component_closure = "MATLAB_BFGS_LineSearch_locked";
    maturity.component_pressure_projection = "verified";
    maturity.component_l2_manufactured = "verified";
    maturity.component_periodic_runner = "production_candidate";
    maturity.component_restart = "bounded_smoke";
    maturity.component_long_time = "not_validated";
    maturity.component_large_grid = "not_validated";
    maturity.component_dirichlet = "not_implemented";
    maturity.production_validated = false;
    maturity.pressure_diagnostic_only = true;
    maturity.report_path = write_maturity_report(maturity, opts);
end

function path = write_maturity_report(maturity, opts)
    if exist(opts.export_dir, 'dir') ~= 7
        mkdir(opts.export_dir);
    end
    path = fullfile(opts.export_dir, 'periodic_solver_maturity_round38.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_solver_maturity_summary:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Maturity Round 38\n\n');
    fprintf(fid, 'Status: bounded production-candidate periodic BE2 solver workflow.\n\n');
    fprintf(fid, 'This is not a fully production-validated solver.\n\n');
    report = maturity;
    if isfield(report, 'report_path')
        report = rmfield(report, 'report_path');
    end
    names = fieldnames(report);
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %s\n', names{k}, value_text(report.(names{k})));
    end
end

function out = value_text(value)
    if islogical(value)
        out = mat2str(value);
    elseif isstring(value) || ischar(value)
        out = char(value);
    elseif isnumeric(value)
        out = mat2str(value);
    else
        out = '';
    end
end
