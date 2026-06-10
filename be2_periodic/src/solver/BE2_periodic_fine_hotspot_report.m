function hotspot = BE2_periodic_fine_hotspot_report(profile, opts)
%BE2_PERIODIC_FINE_HOTSPOT_REPORT Export Round 45 fine hotspot table.
    if nargin < 1 || isempty(profile)
        profile = BE2_run_periodic_fine_profiled_case();
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round45');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    rows = make_rows(profile);
    rank = rank_rows(rows);
    hotspot = struct();
    hotspot.rows = rows;
    hotspot.hotspot_rank = rank;
    hotspot.conclusion = choose_conclusion(rank);
    hotspot.csv_path = fullfile(out_dir, 'fine_hotspot_report.csv');
    hotspot.md_path = fullfile(out_dir, 'fine_hotspot_report.md');
    hotspot.safe_recommendations = safe_recommendations(rank);
    hotspot.forbidden_recommendations_detected = detect_forbidden( ...
        hotspot.safe_recommendations);
    hotspot.recommendations_path = fullfile(out_dir, ...
        'safe_optimization_recommendations_round45.md');
    write_hotspot_csv(hotspot.csv_path, rows);
    write_hotspot_md(hotspot.md_path, hotspot);
    write_recommendations(hotspot.recommendations_path, hotspot);
end

function rows = make_rows(profile)
    allowed = ["analytic_jvp_apply", "gmres_operator_calls", ...
        "residual_evaluation", "closure_pointwise_bfgs", ...
        "closure_block_assembly", "projection", "export", ...
        "diagnostics", "unknown_inner_solver"];
    rows = repmat(empty_row(), numel(allowed), 1);
    for k = 1:numel(allowed)
        stage = char(allowed(k));
        rows(k).stage = allowed(k);
        rows(k).total_time = field_value(profile.time_by_stage, stage, 0);
        rows(k).fraction = field_value(profile.fraction_by_stage, stage, 0);
        rows(k).call_count = field_value(profile.call_count_by_stage, stage, 0);
        rows(k).mean_time = field_value(profile.mean_time_by_stage, stage, 0);
        rows(k).max_time = field_value(profile.max_time_by_stage, stage, 0);
        rows(k).notes = stage_note(allowed(k));
    end
end

function rank = rank_rows(rows)
    values = [rows.total_time];
    idx = find(values > 0);
    if isempty(idx)
        rank = "unknown_inner_solver";
        return;
    end
    [~, order] = sort(values(idx), 'descend');
    rank = string({rows(idx(order)).stage});
    if ~any(rank == "unknown_inner_solver")
        rank(end + 1) = "unknown_inner_solver";
    end
end

function conclusion = choose_conclusion(rank)
    if isempty(rank) || rank(1) == "unknown_inner_solver"
        conclusion = "fine_profile_limited_by_unknown_inner_solver";
    elseif rank(1) == "analytic_jvp_apply" || ...
            rank(1) == "gmres_operator_calls"
        conclusion = "fine_profile_indicates_jvp_gmres_hotspot";
    elseif rank(1) == "closure_pointwise_bfgs" || ...
            rank(1) == "closure_block_assembly"
        conclusion = "fine_profile_indicates_closure_hotspot";
    elseif rank(1) == "projection"
        conclusion = "fine_profile_indicates_projection_hotspot";
    elseif rank(1) == "export"
        conclusion = "fine_profile_indicates_export_hotspot";
    else
        conclusion = "fine_profile_generated";
    end
end

function rec = safe_recommendations(~)
    rec = ["instrument GMRES operator call allocation", ...
        "preallocate temporary arrays in JVP apply", ...
        "cache FFT wave-number arrays", ...
        "cache constant spectral operators", ...
        "reduce diagnostics sampling frequency", ...
        "batch export after run", ...
        "avoid heavy closure block saving", ...
        "profile closure warm-start behavior", ...
        "audit vectorization of closure block assembly"];
end

function detected = detect_forbidden(rec)
    forbidden = ["replace BFGS", "replace LineSearch", ...
        "loosen tolerances", "skip projection", ...
        "drop admissibility check", "change residual/JVP formulas"];
    text = lower(join(rec(:)', " "));
    detected = false;
    for k = 1:numel(forbidden)
        detected = detected || contains(text, lower(forbidden(k)));
    end
end

function write_hotspot_csv(path, rows)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_fine_hotspot_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, 'stage,total_time,fraction,call_count,mean_time,max_time,notes\n');
    for k = 1:numel(rows)
        fprintf(fid, '"%s",%.16g,%.16g,%.16g,%.16g,%.16g,"%s"\n', ...
            char(rows(k).stage), rows(k).total_time, rows(k).fraction, ...
            rows(k).call_count, rows(k).mean_time, rows(k).max_time, ...
            char(rows(k).notes));
    end
end

function write_hotspot_md(path, hotspot)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_fine_hotspot_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 45 Fine Hotspot Report\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, '- `conclusion`: %s\n', char(hotspot.conclusion));
    fprintf(fid, '- `hotspot_rank`: %s\n\n', ...
        strjoin(cellstr(string(hotspot.hotspot_rank)), ', '));
    fprintf(fid, '| stage | total_time | fraction | call_count | mean_time | max_time | notes |\n');
    fprintf(fid, '| --- | --- | --- | --- | --- | --- | --- |\n');
    for k = 1:numel(hotspot.rows)
        r = hotspot.rows(k);
        fprintf(fid, '| %s | %.16g | %.16g | %.16g | %.16g | %.16g | %s |\n', ...
            char(r.stage), r.total_time, r.fraction, r.call_count, ...
            r.mean_time, r.max_time, char(r.notes));
    end
end

function write_recommendations(path, hotspot)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_fine_hotspot_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 45 Safe Optimization Recommendations\n\n');
    fprintf(fid, 'These recommendations preserve mathematical semantics.\n\n');
    fprintf(fid, 'Pressure remains diagnostic-only.\n\n');
    for k = 1:numel(hotspot.safe_recommendations)
        fprintf(fid, '- %s\n', char(hotspot.safe_recommendations(k)));
    end
    fprintf(fid, '\n- `forbidden_recommendations_detected`: %.16g\n', ...
        double(hotspot.forbidden_recommendations_detected));
end

function row = empty_row()
    row = struct('stage', "", 'total_time', 0, 'fraction', 0, ...
        'call_count', 0, 'mean_time', 0, 'max_time', 0, 'notes', "");
end

function note = stage_note(stage)
    switch string(stage)
        case "unknown_inner_solver"
            note = "remaining or unseparated inner solver work";
        case "gmres_operator_calls"
            note = "operator apply timing; final residual check may be included";
        otherwise
            note = "passive nested timing";
    end
end

function value = field_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = double(s.(name));
    else
        value = default_value;
    end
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
