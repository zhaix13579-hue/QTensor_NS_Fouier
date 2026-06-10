function scaling = BE2_periodic_runtime_scaling_report(profiles_or_saved, opts)
%BE2_PERIODIC_RUNTIME_SCALING_REPORT Build bounded runtime scaling report.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    if nargin < 1 || isempty(profiles_or_saved)
        profiles_or_saved = default_saved_rows(opts);
    end
    rows = normalize_rows(profiles_or_saved);
    scaling = summarize_scaling(rows);
    scaling.summary_path = write_scaling_report(scaling, rows, opts);
end

function rows = default_saved_rows(opts)
    trend = BE2_periodic_saved_n32_trend_reader([], opts);
    rows = trend.rows;
    round43 = fullfile(fileparts(BE2_make_periodic_solver_options(opts).export_dir), ...
        'reports', 'round43', 'cross_grid_diagnostics_summary.csv');
    if exist(round43, 'file') == 2
        extra = BE2_periodic_saved_n32_trend_reader(round43, opts);
        rows = [rows; extra.rows];
    end
end

function rows = normalize_rows(input)
    rows = repmat(empty_row(), 0, 1);
    if isstruct(input) && isfield(input, 'rows')
        input = input.rows;
    end
    if ~isstruct(input)
        return;
    end
    for k = 1:numel(input)
        row = empty_row();
        row.Nx = get_field(input(k), 'Nx', NaN);
        row.Ny = get_field(input(k), 'Ny', row.Nx);
        row.grid = row.Nx;
        row.runtime_per_step = get_field(input(k), 'runtime_per_step', ...
            runtime_per_step(get_field(input(k), 'runtime_total', NaN), ...
            first_finite([get_field(input(k), 'num_steps_completed', NaN), ...
            get_field(input(k), 'total_steps_completed', NaN)])));
        row.mean_gmres_iterations = get_field(input(k), ...
            'mean_gmres_iterations', NaN);
        row.max_gmres_iterations = get_field(input(k), ...
            'max_gmres_iterations', NaN);
        row.max_closure_iter = get_field(input(k), ...
            'max_closure_iter', NaN);
        row.max_closure_grad_norm = get_field(input(k), ...
            'max_closure_grad_norm', NaN);
        row.case_name = string(get_field(input(k), 'case_name', ...
            "case_" + string(k)));
        rows(end + 1, 1) = row; %#ok<AGROW>
    end
    rows = rows(isfinite([rows.grid]) & isfinite([rows.runtime_per_step]));
end

function scaling = summarize_scaling(rows)
    grids = unique([rows.grid], 'stable');
    runtime = NaN(size(grids));
    mean_gmres = NaN(size(grids));
    max_gmres = NaN(size(grids));
    max_closure = NaN(size(grids));
    closure_grad = NaN(size(grids));
    for k = 1:numel(grids)
        idx = [rows.grid] == grids(k);
        runtime(k) = mean_finite([rows(idx).runtime_per_step]);
        mean_gmres(k) = mean_finite([rows(idx).mean_gmres_iterations]);
        max_gmres(k) = max_finite([rows(idx).max_gmres_iterations]);
        max_closure(k) = max_finite([rows(idx).max_closure_iter]);
        closure_grad(k) = max_finite([rows(idx).max_closure_grad_norm]);
    end
    scaling = struct();
    scaling.grid_levels = grids;
    scaling.runtime_per_step = runtime;
    if ~isempty(runtime) && isfinite(runtime(1)) && runtime(1) > 0
        scaling.runtime_ratio = runtime ./ runtime(1);
    else
        scaling.runtime_ratio = NaN(size(runtime));
    end
    scaling.mean_gmres_iterations = mean_gmres;
    scaling.max_gmres_iterations = max_gmres;
    scaling.max_closure_iter = max_closure;
    scaling.max_closure_grad_norm = closure_grad;
    scaling.estimated_scaling_notes = ...
        "bounded saved/profiled evidence; not benchmark-stable scaling";
    scaling.hotspot_rank = hotspot_rank(scaling);
    scaling.conclusion = choose_conclusion(scaling);
    scaling.pressure_diagnostic_only = true;
    scaling.production_validated = false;
end

function rank = hotspot_rank(scaling)
    rank = strings(0, 1);
    if any(isfinite(scaling.max_gmres_iterations)) && ...
            max_finite(scaling.max_gmres_iterations) >= 12
        rank(end + 1, 1) = "gmres_iterations";
    end
    if any(isfinite(scaling.max_closure_iter)) && ...
            max_finite(scaling.max_closure_iter) >= 8
        rank(end + 1, 1) = "closure_pointwise_calls";
    end
    if any(isfinite(scaling.runtime_ratio)) && ...
            max_finite(scaling.runtime_ratio) >= 4
        rank(end + 1, 1) = "grid_runtime_growth";
    end
    if isempty(rank)
        rank = "outer_step_total";
    end
end

function conclusion = choose_conclusion(scaling)
    if numel(scaling.grid_levels) < 2
        conclusion = "runtime_scaling_limited_by_missing_data";
    elseif any(scaling.hotspot_rank == "gmres_iterations")
        conclusion = "runtime_scaling_indicates_gmres_hotspot";
    elseif any(scaling.hotspot_rank == "closure_pointwise_calls")
        conclusion = "runtime_scaling_indicates_closure_hotspot";
    else
        conclusion = "runtime_scaling_profile_generated";
    end
end

function path = write_scaling_report(scaling, rows, opts)
    solver_opts = BE2_make_periodic_solver_options(opts);
    out_dir = fullfile(solver_opts.export_dir, 'round44');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'runtime_scaling_report.md');
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_periodic_runtime_scaling_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 44 Runtime Scaling Report\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fprintf(fid, 'This is bounded runtime evidence, not benchmark-stable ');
    fprintf(fid, 'production scaling.\n\n');
    fprintf(fid, '- `conclusion`: %s\n', char(scaling.conclusion));
    fprintf(fid, '- `grid_levels`: %s\n', mat2str(scaling.grid_levels, 8));
    fprintf(fid, '- `runtime_per_step`: %s\n', ...
        mat2str(scaling.runtime_per_step, 8));
    fprintf(fid, '- `runtime_ratio`: %s\n', ...
        mat2str(scaling.runtime_ratio, 8));
    fprintf(fid, '- `hotspot_rank`: %s\n\n', ...
        char(join(scaling.hotspot_rank(:)', ', ')));
    fprintf(fid, '| case_name | grid | runtime_per_step | max_gmres | ');
    fprintf(fid, 'max_closure_iter |\n');
    fprintf(fid, '| --- | --- | --- | --- | --- |\n');
    for k = 1:numel(rows)
        fprintf(fid, '| %s | %.16g | %.16g | %.16g | %.16g |\n', ...
            char(rows(k).case_name), rows(k).grid, ...
            rows(k).runtime_per_step, rows(k).max_gmres_iterations, ...
            rows(k).max_closure_iter);
    end
end

function row = empty_row()
    row = struct('case_name', "", 'Nx', NaN, 'Ny', NaN, 'grid', NaN, ...
        'runtime_per_step', NaN, 'mean_gmres_iterations', NaN, ...
        'max_gmres_iterations', NaN, 'max_closure_iter', NaN, ...
        'max_closure_grad_norm', NaN);
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
    end
end

function value = first_finite(values)
    values = values(isfinite(values));
    if isempty(values), value = NaN; else, value = values(1); end
end

function value = mean_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = mean(x); end
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x), value = NaN; else, value = max(x); end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
