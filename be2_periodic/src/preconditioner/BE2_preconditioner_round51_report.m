function report = BE2_preconditioner_round51_report(presult, opts)
%BE2_PRECONDITIONER_ROUND51_REPORT Export Chinese P0 smoke report.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round51');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    report = presult;
    report.path = fullfile(out_dir, 'P0_preconditioner_smoke.md');
    write_md(report.path, presult);
end

function write_md(path, p)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_preconditioner_round51_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 51 P0 右预条件 GMRES smoke\n\n');
    fprintf(fid, 'P0 是近似右预条件器；GMRES operator 仍是原 exact analytic JVP。\n\n');
    fprintf(fid, '- `success`: %.16g\n', double(p.success));
    fprintf(fid, '- `reason`: %s\n', char(p.reason));
    fprintf(fid, '- `gmres_iterations_without_prec`: %.16g\n', ...
        p.gmres_iterations_without_prec);
    fprintf(fid, '- `gmres_iterations_with_prec`: %.16g\n', ...
        p.gmres_iterations_with_prec);
    fprintf(fid, '- `linear_residual_without_prec`: %.16g\n', ...
        p.linear_residual_without_prec);
    fprintf(fid, '- `linear_residual_with_prec`: %.16g\n', ...
        p.linear_residual_with_prec);
    fprintf(fid, '- `newton_residual_after_step_without_prec`: %.16g\n', ...
        p.newton_residual_after_step_without_prec);
    fprintf(fid, '- `newton_residual_after_step_with_prec`: %.16g\n', ...
        p.newton_residual_after_step_with_prec);
    fprintf(fid, '- `runtime_without_prec`: %.16g\n', p.runtime_without_prec);
    fprintf(fid, '- `runtime_with_prec`: %.16g\n', p.runtime_with_prec);
    fprintf(fid, '- `prec_setup_time`: %.16g\n', p.prec_setup_time);
    fprintf(fid, '- `prec_apply_time`: %.16g\n', p.prec_apply_time);
    fprintf(fid, '- `preconditioner_replaces_jvp`: %.16g\n', ...
        double(p.preconditioner_replaces_jvp));
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
end

function out = default_export_dir()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    out = fullfile(root, 'reports');
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
