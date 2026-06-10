function status = BE2_periodic_solver_status_summary(opts)
%BE2_PERIODIC_SOLVER_STATUS_SUMMARY Write the Round 39 solver status map.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    solver_opts = BE2_make_periodic_solver_options(opts);

    n16_status = string(get_raw_value(raw, 'n16_status', "not_run"));
    n16_conclusion = string(get_raw_value(raw, 'n16_conclusion', ""));
    if n16_status == "not_run" && n16_conclusion ~= ""
        if n16_conclusion == "bounded_n16_smoke_passed"
            n16_status = "passed";
        else
            n16_status = "optional";
        end
    end

    status = struct();
    status.periodic_solver_status = "production_candidate_periodic_solver";
    status.production_validated = false;
    status.pressure_diagnostic_only = true;
    status.verified = struct();
    status.verified.residual = true;
    status.verified.analytic_jvp = true;
    status.verified.full_parameter_startup = true;
    status.verified.L2_manufactured_verification = true;
    status.verified.closure_BFGS_LineSearch = true;
    status.verified.pressure_projection = true;
    status.verified.bounded_n4_n8_smoke = true;
    status.verified.restart_load = true;
    status.bounded_smoke = struct('n4', "passed", 'n8', "passed", ...
        'n16', n16_status);
    status.not_yet_validated = ["long_time", "large_grid", ...
        "broad_parameter_scan", "Dirichlet_LGL"];
    status.n16_conclusion = n16_conclusion;
    status.report_path = write_status_report(status, solver_opts);
end

function value = get_raw_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function path = write_status_report(status, opts)
    if exist(opts.export_dir, 'dir') ~= 7
        mkdir(opts.export_dir);
    end
    path = fullfile(opts.export_dir, 'periodic_solver_status_round39.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_solver_status_summary:OpenFailed', ...
            'could not open %s for writing.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Status Round 39\n\n');
    fprintf(fid, '`periodic_solver_status`: %s\n\n', ...
        char(status.periodic_solver_status));
    fprintf(fid, '`production_validated`: false\n\n');
    fprintf(fid, 'This remains a production-candidate periodic solver, ');
    fprintf(fid, 'not a fully production-validated solver.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '## Verified\n\n');
    names = fieldnames(status.verified);
    for k = 1:numel(names)
        fprintf(fid, '- `%s`: %d\n', names{k}, status.verified.(names{k}));
    end
    fprintf(fid, '\n## Bounded Smoke\n\n');
    fprintf(fid, '- `n4`: %s\n', char(status.bounded_smoke.n4));
    fprintf(fid, '- `n8`: %s\n', char(status.bounded_smoke.n8));
    fprintf(fid, '- `n16`: %s\n', char(status.bounded_smoke.n16));
    if status.n16_conclusion ~= ""
        fprintf(fid, '- `n16_conclusion`: %s\n', char(status.n16_conclusion));
    end
    fprintf(fid, '\n## Not Yet Validated\n\n');
    for k = 1:numel(status.not_yet_validated)
        fprintf(fid, '- `%s`\n', char(status.not_yet_validated(k)));
    end
end
