function summary = BE2_periodic_round45_summary(profile, eq, hotspot, opts)
%BE2_PERIODIC_ROUND45_SUMMARY Export combined Round 45 status summary.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    if exist(export_dir, 'dir') ~= 7
        mkdir(export_dir);
    end
    path = fullfile(export_dir, 'periodic_solver_round45_summary.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_round45_summary:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic Solver Round 45 Summary\n\n');
    fprintf(fid, 'The periodic BE2 solver is a medium-grid-bounded, ');
    fprintf(fid, 'resumable, passively-profiled, diagnostics-exportable ');
    fprintf(fid, 'production-candidate workflow.\n\n');
    fprintf(fid, 'It is not fully production-validated.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '## Fine Profiled Run\n\n');
    fprintf(fid, '- `case_name`: %s\n', char(profile.case_name));
    fprintf(fid, '- `success`: %.16g\n', double(profile.success));
    fprintf(fid, '- `reason`: %s\n', char(profile.reason));
    fprintf(fid, '- `conclusion`: %s\n', char(profile.conclusion));
    fprintf(fid, '- `Nx`: %.16g\n', profile.Nx);
    fprintf(fid, '- `Ny`: %.16g\n', profile.Ny);
    fprintf(fid, '- `num_steps_completed`: %.16g\n', ...
        profile.num_steps_completed);
    fprintf(fid, '- `runtime_total`: %.16g\n', profile.runtime_total);
    fprintf(fid, '- `runtime_per_step`: %.16g\n', ...
        profile.runtime_per_step);
    fprintf(fid, '- `hotspot_rank`: %s\n\n', ...
        strjoin(cellstr(string(profile.hotspot_rank)), ', '));
    fprintf(fid, '## Fine Timing Summary\n\n');
    fprintf(fid, '- `jvp_apply_total_time`: %.16g\n', ...
        profile.jvp_apply_total_time);
    fprintf(fid, '- `jvp_apply_call_count`: %.16g\n', ...
        profile.jvp_apply_call_count);
    fprintf(fid, '- `gmres_total_time`: %.16g\n', ...
        profile.gmres_total_time);
    fprintf(fid, '- `gmres_call_count`: %.16g\n', ...
        profile.gmres_call_count);
    fprintf(fid, '- `residual_eval_total_time`: %.16g\n', ...
        profile.residual_eval_total_time);
    fprintf(fid, '- `residual_eval_call_count`: %.16g\n', ...
        profile.residual_eval_call_count);
    fprintf(fid, '- `closure_total_time`: %.16g\n', ...
        profile.closure_total_time);
    fprintf(fid, '- `closure_pointwise_total_time`: %.16g\n', ...
        profile.closure_pointwise_total_time);
    fprintf(fid, '- `closure_block_assembly_time`: %.16g\n', ...
        profile.closure_block_assembly_time);
    fprintf(fid, '- `projection_total_time`: %.16g\n', ...
        profile.projection_total_time);
    fprintf(fid, '- `export_total_time`: %.16g\n\n', ...
        profile.export_total_time);
    fprintf(fid, '## Profile On/Off Equivalence\n\n');
    fprintf(fid, '- `success`: %.16g\n', double(eq.success));
    fprintf(fid, '- `reason`: %s\n', char(eq.reason));
    fprintf(fid, '- `q_l2`: %.16g\n', eq.q_l2);
    fprintf(fid, '- `v_l2`: %.16g\n', eq.v_l2);
    fprintf(fid, '- `combined_qv_l2`: %.16g\n', eq.combined_qv_l2);
    fprintf(fid, '- `p_zero_mean_l2`: %.16g\n\n', eq.p_zero_mean_l2);
    fprintf(fid, '## Hotspot Report\n\n');
    fprintf(fid, '- `conclusion`: %s\n', char(hotspot.conclusion));
    fprintf(fid, '- `hotspot_rank`: %s\n', ...
        strjoin(cellstr(string(hotspot.hotspot_rank)), ', '));
    fprintf(fid, '- `forbidden_recommendations_detected`: %.16g\n\n', ...
        double(hotspot.forbidden_recommendations_detected));
    fprintf(fid, '## Status\n\n');
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
    fprintf(fid, '- `formula_change`: false\n');

    summary = struct();
    summary.path = path;
    summary.production_validated = false;
    summary.pressure_diagnostic_only = true;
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
