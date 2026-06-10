function display = BE2_round51_efficiency_and_solver_display( ...
        pbench32, jreport, presult, opts)
%BE2_ROUND51_EFFICIENCY_AND_SOLVER_DISPLAY Export Round 51 tables.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round51');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    display = struct();
    display.note = "All runtime comparisons are bounded MATLAB benchmark results, not production-scale performance guarantees.";
    display.closure_rows = closure_rows(pbench32);
    display.jvp_rows = jvp_rows(jreport);
    display.prec_rows = prec_rows(presult);
    display.closure_csv = fullfile(out_dir, 'closure_parfor_n32_efficiency.csv');
    display.closure_md = fullfile(out_dir, 'closure_parfor_n32_efficiency.md');
    display.jvp_csv = fullfile(out_dir, 'pointwise_jvp_efficiency.csv');
    display.jvp_md = fullfile(out_dir, 'pointwise_jvp_efficiency.md');
    display.prec_csv = fullfile(out_dir, 'P0_preconditioner_efficiency.csv');
    display.prec_md = fullfile(out_dir, 'P0_preconditioner_efficiency.md');
    display.tex = fullfile(out_dir, 'round51_efficiency_summary.tex');
    write_csv(display.closure_csv, display.closure_rows);
    write_md(display.closure_md, 'Round 51 closure parfor n≈32 效率', ...
        display.closure_rows, display.note);
    write_csv(display.jvp_csv, display.jvp_rows);
    write_md(display.jvp_md, 'Round 51 pointwise JVP 效率', ...
        display.jvp_rows, display.note);
    write_csv(display.prec_csv, display.prec_rows);
    write_md(display.prec_md, 'Round 51 P0 预条件 GMRES 效率', ...
        display.prec_rows, display.note);
    write_tex(display.tex, display);
    display.production_validated = false;
    display.pressure_diagnostic_only = true;
end

function rows = closure_rows(pbench32)
    raw = pbench32.rows;
    if isempty(raw)
        rows = empty_row();
        rows.case_name = "closure_parfor_n32";
        rows.recommendation = "no_rows";
        return;
    end
    keys = unique([[raw.grid].', [raw.requested_worker_count].'], 'rows');
    rows = repmat(empty_row(), size(keys, 1), 1);
    for k = 1:size(keys, 1)
        mask = [raw.grid] == keys(k, 1) & ...
            [raw.requested_worker_count] == keys(k, 2);
        r = raw(mask);
        rows(k) = empty_row();
        rows(k).case_name = "closure_parfor";
        rows(k).grid = keys(k, 1);
        rows(k).worker_count = max([r.worker_count]);
        rows(k).runtime_before = mean_finite([r.serial_time]);
        rows(k).runtime_after = mean_finite([r.parallel_time_excluding_pool_startup]);
        rows(k).runtime_per_apply_before = rows(k).runtime_before;
        rows(k).runtime_per_apply_after = rows(k).runtime_after;
        rows(k).speedup = mean_finite([r.speedup_excluding_pool]);
        rows(k).equivalence_pass = all([r.equivalence_pass]);
        rows(k).recommendation = pbench32.recommendation;
        rows(k).reason = pbench32.reason;
    end
end

function rows = jvp_rows(jreport)
    rows = empty_row();
    rows.case_name = "expanded_pointwise_jvp_local_apply";
    rows.grid = jreport.grid;
    rows.worker_count = 0;
    rows.runtime_before = jreport.runtime_before;
    rows.runtime_after = jreport.runtime_after;
    rows.runtime_per_apply_before = jreport.runtime_before;
    rows.runtime_per_apply_after = jreport.runtime_after;
    rows.speedup = jreport.speedup_expanded_full_path;
    rows.equivalence_pass = jreport.equivalence_pass;
    rows.recommendation = "safe_partial_pointwise_subpath";
    rows.reason = "partial_full_path_timing_not_production_speedup";
end

function rows = prec_rows(p)
    rows = empty_row();
    rows.case_name = "P0_right_preconditioned_GMRES";
    rows.grid = NaN;
    rows.worker_count = 0;
    rows.runtime_before = p.runtime_without_prec;
    rows.runtime_after = p.runtime_with_prec;
    rows.gmres_iterations_before = p.gmres_iterations_without_prec;
    rows.gmres_iterations_after = p.gmres_iterations_with_prec;
    rows.linear_residual_before = p.linear_residual_without_prec;
    rows.linear_residual_after = p.linear_residual_with_prec;
    rows.newton_residual_before = p.newton_residual_after_step_without_prec;
    rows.newton_residual_after = p.newton_residual_after_step_with_prec;
    rows.speedup = p.runtime_without_prec ./ max(p.runtime_with_prec, eps);
    rows.equivalence_pass = p.success;
    rows.recommendation = p.reason;
    rows.reason = p.reason;
end

function row = empty_row()
    row = struct('case_name', "", 'grid', NaN, 'worker_count', NaN, ...
        'runtime_before', NaN, 'runtime_after', NaN, ...
        'runtime_per_apply_before', NaN, 'runtime_per_apply_after', NaN, ...
        'gmres_iterations_before', NaN, 'gmres_iterations_after', NaN, ...
        'linear_residual_before', NaN, 'linear_residual_after', NaN, ...
        'newton_residual_before', NaN, 'newton_residual_after', NaN, ...
        'speedup', NaN, 'equivalence_pass', false, ...
        'recommendation', "", 'reason', "");
end

function write_csv(path, rows)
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

function write_md(path, title, rows, note)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# %s\n\n', title);
    fprintf(fid, '%s\n\n', char(note));
    fprintf(fid, '| case | grid | workers | before | after | speedup | pass | recommendation | reason |\n');
    fprintf(fid, '| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |\n');
    for k = 1:numel(rows)
        r = rows(k);
        fprintf(fid, '| %s | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %s | %s |\n', ...
            char(r.case_name), r.grid, r.worker_count, ...
            r.runtime_before, r.runtime_after, r.speedup, ...
            double(r.equivalence_pass), char(r.recommendation), ...
            char(r.reason));
    end
end

function write_tex(path, display)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Round 51 efficiency summary\n');
    fprintf(fid, '%% %s\n', char(display.note));
    fprintf(fid, '\\begin{tabular}{lrrr}\n');
    fprintf(fid, 'case & grid & speedup & pass \\\\\n');
    fprintf(fid, '\\hline\n');
    rows = [display.closure_rows(:); display.jvp_rows(:); display.prec_rows(:)];
    for k = 1:numel(rows)
        r = rows(k);
        fprintf(fid, '%s & %.0f & %.6g & %.0f \\\\\n', ...
            tex_escape(char(r.case_name)), r.grid, r.speedup, ...
            double(r.equivalence_pass));
    end
    fprintf(fid, '\\end{tabular}\n');
end

function fields = display_fields()
    fields = {'case_name', 'grid', 'worker_count', 'runtime_before', ...
        'runtime_after', 'runtime_per_apply_before', ...
        'runtime_per_apply_after', 'gmres_iterations_before', ...
        'gmres_iterations_after', 'linear_residual_before', ...
        'linear_residual_after', 'newton_residual_before', ...
        'newton_residual_after', 'speedup', 'equivalence_pass', ...
        'recommendation', 'reason'};
end

function value = mean_finite(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = mean(x);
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

function text = tex_escape(text)
    text = strrep(text, '_', '\_');
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_round51_efficiency_and_solver_display:OpenFailed', ...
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
