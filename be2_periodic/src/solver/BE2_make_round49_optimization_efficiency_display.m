function display = BE2_make_round49_optimization_efficiency_display(eq, bench, opts)
%BE2_MAKE_ROUND49_OPTIMIZATION_EFFICIENCY_DISPLAY Export before/after table.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    if nargin < 1 || isempty(eq)
        eq = struct();
    end
    baseline = bench.rows(1);
    rows = repmat(empty_display_row(), numel(bench.rows), 1);
    for k = 1:numel(bench.rows)
        rows(k) = make_row(bench.rows(k), baseline, bench, eq);
    end

    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round49');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    display = struct();
    display.rows = rows;
    display.note = "All runtime comparisons are MATLAB bounded benchmark results, not production-scale performance guarantees.";
    display.csv_path = fullfile(out_dir, 'optimization_efficiency_display.csv');
    display.md_path = fullfile(out_dir, 'optimization_efficiency_display.md');
    display.tex_path = fullfile(out_dir, 'optimization_efficiency_display.tex');
    display.pressure_diagnostic_only = true;
    display.production_validated = false;
    write_display_csv(display.csv_path, display);
    write_display_md(display.md_path, display);
    write_display_tex(display.tex_path, display);
end

function out = make_row(row, baseline, bench, eq)
    out = empty_display_row();
    out.optimization_case = row.name;
    out.enabled_flags = join_flags(row.enabled_flags);
    out.equivalence_pass = row.equivalence_pass;
    out.runtime_total_before = baseline.runtime_total;
    out.runtime_total_after = row.runtime_total;
    out.runtime_per_step_before = baseline.runtime_per_step;
    out.runtime_per_step_after = row.runtime_per_step;
    out.closure_time_before = baseline.closure_time;
    out.closure_time_after = row.closure_time;
    out.jvp_time_before = baseline.jvp_time;
    out.jvp_time_after = row.jvp_time;
    out.gmres_time_before = baseline.gmres_time;
    out.gmres_time_after = row.gmres_time;
    out.residual_time_before = baseline.residual_time;
    out.residual_time_after = row.residual_time;
    out.speedup_vs_baseline = row.speedup_vs_baseline;
    out.speedup_percent = 100 .* (row.speedup_vs_baseline - 1);
    out.memory_extra_estimate = row.memory_extra_estimate;
    [out.recommendation, out.reason] = recommendation(row, bench, eq);
end

function [rec, reason] = recommendation(row, bench, eq)
    unavailable = ["parallel_toolbox_unavailable", "parallel_pool_unavailable"];
    reason = string(row.reason);
    if isfield(bench, 'closure_backend_reason') && ...
            any(row.enabled_flags == "closure_parfor") && ...
            any(string(bench.closure_backend_reason) == unavailable)
        rec = "parallel_backend_unavailable";
        reason = string(bench.closure_backend_reason);
    elseif ~row.equivalence_pass
        rec = "disabled_not_equivalent";
        if isstruct(eq) && isfield(eq, 'reason')
            reason = string(eq.reason);
        end
    elseif ~isfinite(row.speedup_vs_baseline)
        rec = "inconclusive";
    elseif row.name == "baseline"
        rec = "inconclusive";
        reason = "baseline_reference";
    elseif row.speedup_vs_baseline > 1.02
        rec = "recommend_next_round";
        reason = "equivalent_and_measured_faster";
    elseif row.speedup_vs_baseline >= 0.98
        rec = "no_speedup";
        reason = "equivalent_but_no_clear_speedup";
    else
        rec = "keep_experimental";
        reason = "equivalent_but_slower_in_bounded_benchmark";
    end
end

function row = empty_display_row()
    row = struct('optimization_case', "", 'enabled_flags', "none", ...
        'equivalence_pass', false, 'runtime_total_before', NaN, ...
        'runtime_total_after', NaN, 'runtime_per_step_before', NaN, ...
        'runtime_per_step_after', NaN, 'closure_time_before', NaN, ...
        'closure_time_after', NaN, 'jvp_time_before', NaN, ...
        'jvp_time_after', NaN, 'gmres_time_before', NaN, ...
        'gmres_time_after', NaN, 'residual_time_before', NaN, ...
        'residual_time_after', NaN, 'speedup_vs_baseline', NaN, ...
        'speedup_percent', NaN, 'memory_extra_estimate', NaN, ...
        'recommendation', "inconclusive", 'reason', "");
end

function write_display_csv(path, display)
    fields = display_fields();
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:numel(display.rows)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = csv_value(display.rows(k).(fields{j}));
        end
        fprintf(fid, '%s\n', strjoin(values, ','));
    end
end

function write_display_md(path, display)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Optimization Efficiency Display\n\n');
    fprintf(fid, '%s\n\n', char(display.note));
    fprintf(fid, 'Pressure is diagnostic-only. Production validated is false.\n\n');
    fprintf(fid, '| optimization_case | enabled_flags | equivalence_pass | runtime_total_before | runtime_total_after | runtime_per_step_before | runtime_per_step_after | closure_time_before | closure_time_after | jvp_time_before | jvp_time_after | gmres_time_before | gmres_time_after | residual_time_before | residual_time_after | speedup_vs_baseline | speedup_percent | memory_extra_estimate | recommendation | reason |\n');
    fprintf(fid, '| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |\n');
    for k = 1:numel(display.rows)
        r = display.rows(k);
        fprintf(fid, '| %s | %s | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %s | %s |\n', ...
            char(r.optimization_case), char(r.enabled_flags), ...
            double(r.equivalence_pass), r.runtime_total_before, ...
            r.runtime_total_after, r.runtime_per_step_before, ...
            r.runtime_per_step_after, r.closure_time_before, ...
            r.closure_time_after, r.jvp_time_before, r.jvp_time_after, ...
            r.gmres_time_before, r.gmres_time_after, ...
            r.residual_time_before, r.residual_time_after, ...
            r.speedup_vs_baseline, r.speedup_percent, ...
            r.memory_extra_estimate, char(r.recommendation), ...
            char(r.reason));
    end
end

function write_display_tex(path, display)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Round 49 optimization efficiency display\n');
    fprintf(fid, '%% %s\n', char(display.note));
    fprintf(fid, '\\begin{tabular}{lrrrr}\n');
    fprintf(fid, 'case & equivalent & runtime after & speedup & recommendation \\\\\n');
    fprintf(fid, '\\hline\n');
    for k = 1:numel(display.rows)
        r = display.rows(k);
        fprintf(fid, '%s & %.0f & %.6g & %.6g & %s \\\\\n', ...
            tex_escape(char(r.optimization_case)), ...
            double(r.equivalence_pass), r.runtime_total_after, ...
            r.speedup_vs_baseline, tex_escape(char(r.recommendation)));
    end
    fprintf(fid, '\\end{tabular}\n');
end

function fields = display_fields()
    fields = {'optimization_case', 'enabled_flags', 'equivalence_pass', ...
        'runtime_total_before', 'runtime_total_after', ...
        'runtime_per_step_before', 'runtime_per_step_after', ...
        'closure_time_before', 'closure_time_after', 'jvp_time_before', ...
        'jvp_time_after', 'gmres_time_before', 'gmres_time_after', ...
        'residual_time_before', 'residual_time_after', ...
        'speedup_vs_baseline', 'speedup_percent', ...
        'memory_extra_estimate', 'recommendation', 'reason'};
end

function text = join_flags(flags)
    flags = string(flags);
    flags = flags(strlength(flags) > 0);
    if isempty(flags)
        text = "none";
    else
        text = string(strjoin(cellstr(flags(:).'), '+'));
    end
end

function out = csv_value(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.16g', double(value));
        else
            out = ['"' mat2str(value) '"'];
        end
    elseif isstring(value) || ischar(value)
        text = string(value);
        if numel(text) > 1
            text = strjoin(cellstr(text(:).'), '+');
        end
        out = ['"' strrep(char(text), '"', '""') '"'];
    else
        out = '""';
    end
end

function out = tex_escape(in)
    out = strrep(in, '_', '\_');
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_make_round49_optimization_efficiency_display:OpenFailed', ...
            'could not open %s.', path);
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
