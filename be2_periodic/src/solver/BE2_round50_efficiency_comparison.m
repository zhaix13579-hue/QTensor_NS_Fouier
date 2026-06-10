function display = BE2_round50_efficiency_comparison(bench, pbench, profile, opts)
%BE2_ROUND50_EFFICIENCY_COMPARISON Export Round 50 efficiency tables.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round50');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    display = struct();
    display.note = "All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.";
    display.step_rows = aggregate_step_rows(bench.rows);
    display.parfor_rows = aggregate_parfor_rows(pbench.rows);
    display.profile = profile;
    display.step_csv = fullfile(out_dir, 'step_local_cache_efficiency.csv');
    display.step_md = fullfile(out_dir, 'step_local_cache_efficiency.md');
    display.parfor_csv = fullfile(out_dir, 'closure_parfor_efficiency.csv');
    display.parfor_md = fullfile(out_dir, 'closure_parfor_efficiency.md');
    display.profile_md = fullfile(out_dir, 'selective_profile_efficiency.md');
    display.tex = fullfile(out_dir, 'round50_efficiency_summary.tex');
    display.pressure_diagnostic_only = true;
    display.production_validated = false;
    write_eff_csv(display.step_csv, display.step_rows);
    write_eff_md(display.step_md, display.step_rows, ...
        'Round 50 step-local cache 效率对比', display.note);
    write_eff_csv(display.parfor_csv, display.parfor_rows);
    write_eff_md(display.parfor_md, display.parfor_rows, ...
        'Round 50 closure parfor 效率对比', display.note);
    write_profile_md(display.profile_md, profile, bench, pbench, display.note);
    write_tex(display.tex, display);
end

function rows = aggregate_step_rows(raw_rows)
    grids = unique([raw_rows.grid]);
    rows = repmat(empty_display_row(), numel(grids), 1);
    for k = 1:numel(grids)
        mask = [raw_rows.grid] == grids(k);
        r = raw_rows(mask);
        rows(k) = make_display_row("step_local_cache_only", grids(k), ...
            numel(r), mean(double([r.equivalence_pass])), ...
            [r.runtime_baseline], [r.runtime_cache], ...
            [r.runtime_per_step_baseline], [r.runtime_per_step_cache], ...
            [r.closure_time_baseline], [r.closure_time_cache], ...
            [r.residual_time_baseline], [r.residual_time_cache], ...
            [r.jvp_time_baseline], [r.jvp_time_cache], ...
            [r.gmres_time_baseline], [r.gmres_time_cache], ...
            [r.speedup], recommendation_step(r), reason_step(r));
    end
end

function rows = aggregate_parfor_rows(raw_rows)
    if isempty(raw_rows)
        rows = empty_display_row();
        return;
    end
    keys = unique([[raw_rows.grid].', [raw_rows.requested_worker_count].'], ...
        'rows');
    rows = repmat(empty_display_row(), size(keys, 1), 1);
    for k = 1:size(keys, 1)
        mask = [raw_rows.grid] == keys(k, 1) & ...
            [raw_rows.requested_worker_count] == keys(k, 2);
        r = raw_rows(mask);
        case_name = "closure_parfor_workers_" + string(keys(k, 2));
        rows(k) = make_display_row(case_name, keys(k, 1), numel(r), ...
            mean(double([r.equivalence_pass])), [r.serial_time], ...
            [r.parallel_time_excluding_pool_startup], NaN, NaN, ...
            NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
            [r.speedup_excluding_pool], recommendation_parfor(r), ...
            reason_parfor(r));
    end
end

function row = make_display_row(case_name, grid, repeat_count, pass_rate, ...
        runtime_before, runtime_after, per_before, per_after, ...
        closure_before, closure_after, residual_before, residual_after, ...
        jvp_before, jvp_after, gmres_before, gmres_after, speedup, ...
        recommendation, reason)
    row = empty_display_row();
    row.optimization_case = case_name;
    row.grid = grid;
    row.repeat_count = repeat_count;
    row.equivalence_pass_rate = pass_rate;
    row.runtime_before_mean = mean_finite(runtime_before);
    row.runtime_after_mean = mean_finite(runtime_after);
    row.runtime_before_std = std_finite(runtime_before);
    row.runtime_after_std = std_finite(runtime_after);
    row.runtime_per_step_before = mean_finite(per_before);
    row.runtime_per_step_after = mean_finite(per_after);
    row.closure_time_before = mean_finite(closure_before);
    row.closure_time_after = mean_finite(closure_after);
    row.residual_time_before = mean_finite(residual_before);
    row.residual_time_after = mean_finite(residual_after);
    row.jvp_time_before = mean_finite(jvp_before);
    row.jvp_time_after = mean_finite(jvp_after);
    row.gmres_time_before = mean_finite(gmres_before);
    row.gmres_time_after = mean_finite(gmres_after);
    row.speedup_mean = mean_finite(speedup);
    row.speedup_std = std_finite(speedup);
    row.speedup_min = min_finite(speedup);
    row.speedup_max = max_finite(speedup);
    row.recommendation = recommendation;
    row.reason = reason;
end

function rec = recommendation_step(rows)
    if any(~[rows.equivalence_pass])
        rec = "do_not_recommend";
    elseif mean([rows.speedup]) >= 1.2
        rec = "recommend_opt_in";
    elseif mean([rows.speedup]) < 1.05
        rec = "keep_experimental";
    else
        rec = "inconclusive";
    end
end

function reason = reason_step(rows)
    if any(~[rows.equivalence_pass])
        reason = "equivalence_failure";
    else
        reason = "step_local_cache_bounded_benchmark";
    end
end

function rec = recommendation_parfor(rows)
    recs = string({rows.recommendation});
    if any(recs == "recommend_for_long_runs")
        rec = "recommend_long_runs";
    elseif all(recs == "parallel_pool_unavailable")
        rec = "parallel_pool_unavailable";
    else
        rec = "keep_experimental";
    end
end

function reason = reason_parfor(rows)
    reasons = string({rows.reason});
    reason = string(strjoin(unique(reasons), "+"));
end

function row = empty_display_row()
    row = struct('optimization_case', "", 'grid', NaN, ...
        'repeat_count', NaN, 'equivalence_pass_rate', NaN, ...
        'runtime_before_mean', NaN, 'runtime_after_mean', NaN, ...
        'runtime_before_std', NaN, 'runtime_after_std', NaN, ...
        'runtime_per_step_before', NaN, 'runtime_per_step_after', NaN, ...
        'closure_time_before', NaN, 'closure_time_after', NaN, ...
        'residual_time_before', NaN, 'residual_time_after', NaN, ...
        'jvp_time_before', NaN, 'jvp_time_after', NaN, ...
        'gmres_time_before', NaN, 'gmres_time_after', NaN, ...
        'speedup_mean', NaN, 'speedup_std', NaN, ...
        'speedup_min', NaN, 'speedup_max', NaN, ...
        'recommendation', "", 'reason', "");
end

function write_eff_csv(path, rows)
    fields = display_fields();
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s\n', strjoin(fields, ','));
    for k = 1:numel(rows)
        values = cell(1, numel(fields));
        for j = 1:numel(fields)
            values{j} = csv_value(rows(k).(fields{j}));
        end
        fprintf(fid, '%s\n', strjoin(values, ','));
    end
end

function write_eff_md(path, rows, title, note)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# %s\n\n', title);
    fprintf(fid, '%s\n\n', char(note));
    fprintf(fid, '| optimization_case | grid | repeat_count | pass_rate | runtime_before | runtime_after | speedup_mean | recommendation | reason |\n');
    fprintf(fid, '| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |\n');
    for k = 1:numel(rows)
        r = rows(k);
        fprintf(fid, '| %s | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %s | %s |\n', ...
            char(r.optimization_case), r.grid, r.repeat_count, ...
            r.equivalence_pass_rate, r.runtime_before_mean, ...
            r.runtime_after_mean, r.speedup_mean, ...
            char(r.recommendation), char(r.reason));
    end
end

function write_profile_md(path, profile, bench, pbench, note)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 50 选择性 profile 效率结论\n\n');
    fprintf(fid, '%s\n\n', char(note));
    fprintf(fid, '- `profile_name`: %s\n', char(profile.name));
    fprintf(fid, '- `profile_flags`: %s\n', char(join_flags(profile.flags)));
    fprintf(fid, '- `is_default`: %.16g\n', double(profile.is_default));
    fprintf(fid, '- `is_opt_in`: %.16g\n', double(profile.is_opt_in));
    fprintf(fid, '- `step_cache_speedup_mean`: %.16g\n', ...
        bench.stats.speedup_mean);
    fprintf(fid, '- `step_cache_equivalence_pass_rate`: %.16g\n', ...
        bench.stats.equivalence_pass_rate);
    fprintf(fid, '- `closure_parfor_recommendation`: %s\n', ...
        char(pbench.recommendation));
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
end

function write_tex(path, display)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Round 50 efficiency summary\n');
    fprintf(fid, '%% %s\n', char(display.note));
    fprintf(fid, '\\begin{tabular}{lrrr}\n');
    fprintf(fid, 'case & grid & speedup & recommendation \\\\\n');
    fprintf(fid, '\\hline\n');
    rows = [display.step_rows(:); display.parfor_rows(:)];
    for k = 1:numel(rows)
        r = rows(k);
        fprintf(fid, '%s & %.0f & %.6g & %s \\\\\n', ...
            tex_escape(char(r.optimization_case)), r.grid, ...
            r.speedup_mean, tex_escape(char(r.recommendation)));
    end
    fprintf(fid, '\\end{tabular}\n');
end

function fields = display_fields()
    fields = {'optimization_case', 'grid', 'repeat_count', ...
        'equivalence_pass_rate', 'runtime_before_mean', ...
        'runtime_after_mean', 'runtime_before_std', 'runtime_after_std', ...
        'runtime_per_step_before', 'runtime_per_step_after', ...
        'closure_time_before', 'closure_time_after', ...
        'residual_time_before', 'residual_time_after', ...
        'jvp_time_before', 'jvp_time_after', 'gmres_time_before', ...
        'gmres_time_after', 'speedup_mean', 'speedup_std', ...
        'speedup_min', 'speedup_max', 'recommendation', 'reason'};
end

function value = mean_finite(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = mean(x);
    end
end

function value = std_finite(x)
    x = x(isfinite(x));
    if numel(x) <= 1
        value = 0;
    else
        value = std(x);
    end
end

function value = min_finite(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = min(x);
    end
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = max(x);
    end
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
        out = ['"' strrep(char(value), '"', '""') '"'];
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
        error('BE2_round50_efficiency_comparison:OpenFailed', ...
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
