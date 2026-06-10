function pbench = BE2_closure_parfor_real_benchmark(opts)
%BE2_CLOSURE_PARFOR_REAL_BENCHMARK Attempt real closure parfor benchmark.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    grids = get_value(opts, 'grid_list', [8, 16, 32]);
    workers = get_value(opts, 'worker_list', [2, 4]);
    repeat_count = get_value(opts, 'repeat_count', 2);
    allow_pool_start = get_value(opts, 'allow_pool_start', true);
    close_pool_after = get_value(opts, 'close_pool_after', true);
    rows = repmat(empty_row(), max(1, numel(grids) * numel(workers) * ...
        repeat_count), 1);
    idx = 0;
    for w = 1:numel(workers)
        [pool_info, started_pool] = ensure_pool(workers(w), allow_pool_start);
        for g = 1:numel(grids)
            for r = 1:repeat_count
                idx = idx + 1;
                rows(idx) = run_one(grids(g), workers(w), r, pool_info, opts);
            end
        end
        if started_pool && close_pool_after
            delete(gcp('nocreate'));
        end
    end
    rows = rows(1:idx);
    pbench = struct();
    pbench.rows = rows;
    pbench.parallel_pool_available = any([rows.parallel_pool_available]);
    pbench.worker_count = [rows.worker_count];
    pbench.grid = [rows.grid];
    pbench.serial_time = [rows.serial_time];
    pbench.parallel_time_including_pool_startup = ...
        [rows.parallel_time_including_pool_startup];
    pbench.parallel_time_excluding_pool_startup = ...
        [rows.parallel_time_excluding_pool_startup];
    pbench.pool_startup_time = [rows.pool_startup_time];
    pbench.speedup_including_pool = [rows.speedup_including_pool];
    pbench.speedup_excluding_pool = [rows.speedup_excluding_pool];
    pbench.closure_rel_error = [rows.closure_rel_error];
    pbench.failure_count_serial = [rows.failure_count_serial];
    pbench.failure_count_parallel = [rows.failure_count_parallel];
    pbench.recommendation = recommendation_from_rows(rows);
    pbench.reason = reason_from_rows(rows);
    pbench.pressure_diagnostic_only = true;
    pbench.production_validated = false;
    pbench.summary_paths = write_reports(pbench, opts);
end

function row = run_one(n, workers, repeat_id, pool_info, opts)
    run_opts = BE2_make_periodic_solver_options(struct('Nx', n, 'Ny', n, ...
        'closure_parallel_backend', "serial"));
    run_opts.initial_case = get_value(opts, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    ops = BE2_periodic_operators(n, n, run_opts.Lx, run_opts.Ly);
    params = BE2_periodic_params_from_options(run_opts);
    state0 = BE2_make_periodic_initial_state(ops, params, run_opts);
    qbar = BE2_compute_qbar(state0.q_cur, state0.q_prev, run_opts);

    serial_opts = run_opts;
    serial_opts.use_closure_parfor = false;
    serial_opts.closure_parallel_backend = "serial";
    t_serial = tic;
    [serial, serial_info] = BE2_closure_solve_from_q_parfor_prototype( ...
        qbar, serial_opts);
    serial_time = toc(t_serial);

    par_opts = run_opts;
    par_opts.use_closure_parfor = true;
    par_opts.closure_parallel_backend = "parfor";
    t_parallel = tic;
    [parallel, parallel_info] = BE2_closure_solve_from_q_parfor_prototype( ...
        qbar, par_opts);
    parallel_time = toc(t_parallel);

    rel = max([rel_l2(serial.M, parallel.M), ...
        rel_l2(serial.M_inv, parallel.M_inv), ...
        rel_l2(serial.N, parallel.N)]);
    equivalent = rel <= 1.0e-12 && ...
        serial_info.closure_failure_count == ...
        parallel_info.closure_failure_count;

    row = empty_row();
    row.grid = n;
    row.repeat_id = repeat_id;
    row.requested_worker_count = workers;
    row.worker_count = max(pool_info.worker_count, parallel_info.worker_count);
    row.parallel_pool_available = pool_info.available;
    row.reason = pool_info.reason;
    if parallel_info.backend_used == "serial" && pool_info.available
        row.reason = parallel_info.reason;
    end
    row.serial_time = serial_time;
    row.parallel_time_excluding_pool_startup = parallel_time;
    row.pool_startup_time = pool_info.pool_startup_time;
    row.parallel_time_including_pool_startup = parallel_time + ...
        pool_info.pool_startup_time;
    row.speedup_excluding_pool = serial_time ./ max(parallel_time, eps);
    row.speedup_including_pool = serial_time ./ ...
        max(row.parallel_time_including_pool_startup, eps);
    row.closure_rel_error = rel;
    row.failure_count_serial = serial_info.closure_failure_count;
    row.failure_count_parallel = parallel_info.closure_failure_count;
    row.equivalence_pass = equivalent;
    row.backend_used = parallel_info.backend_used;
    row.recommendation = recommendation_one(row);
end

function [info, started_pool] = ensure_pool(workers, allow_pool_start)
    info = struct('available', false, 'reason', ...
        "parallel_toolbox_unavailable", 'worker_count', 0, ...
        'pool_startup_time', 0);
    started_pool = false;
    if exist('parpool', 'file') ~= 2 || exist('gcp', 'file') ~= 2
        return;
    end
    if exist('license', 'builtin') == 5 && ...
            ~license('test', 'Distrib_Computing_Toolbox')
        return;
    end
    pool = gcp('nocreate');
    if isempty(pool)
        if ~allow_pool_start
            info.reason = "parallel_pool_unavailable";
            return;
        end
        try
            t_pool = tic;
            pool = parpool('local', workers);
            info.pool_startup_time = toc(t_pool);
            started_pool = true;
        catch
            info.reason = "parallel_pool_unavailable";
            return;
        end
    end
    info.available = true;
    info.reason = "parallel_pool_available";
    info.worker_count = pool.NumWorkers;
end

function rec = recommendation_one(row)
    if ~row.parallel_pool_available
        rec = "parallel_pool_unavailable";
    elseif ~row.equivalence_pass
        rec = "do_not_recommend";
    elseif row.speedup_excluding_pool > 1.2
        rec = "recommend_for_long_runs";
    elseif row.speedup_including_pool < 1
        rec = "long_run_only_or_experimental";
    else
        rec = "keep_experimental";
    end
end

function rec = recommendation_from_rows(rows)
    recs = string({rows.recommendation});
    if any(recs == "recommend_for_long_runs")
        rec = "recommend_for_long_runs";
    elseif any(recs == "do_not_recommend")
        rec = "do_not_recommend";
    elseif all(recs == "parallel_pool_unavailable")
        rec = "parallel_pool_unavailable";
    else
        rec = "keep_experimental";
    end
end

function reason = reason_from_rows(rows)
    reasons = string({rows.reason});
    if all(reasons == "parallel_pool_unavailable")
        reason = "parallel_pool_unavailable";
    elseif all(reasons == "parallel_toolbox_unavailable")
        reason = "parallel_toolbox_unavailable";
    else
        reason = strjoin(unique(reasons), "+");
    end
end

function paths = write_reports(pbench, opts)
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round50');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    paths = struct();
    paths.csv = fullfile(out_dir, 'closure_parfor_real_benchmark.csv');
    paths.md = fullfile(out_dir, 'closure_parfor_real_benchmark.md');
    write_csv(paths.csv, pbench.rows);
    write_md(paths.md, pbench);
end

function write_csv(path, rows)
    fields = {'grid', 'repeat_id', 'requested_worker_count', ...
        'worker_count', 'parallel_pool_available', 'reason', ...
        'serial_time', 'parallel_time_including_pool_startup', ...
        'parallel_time_excluding_pool_startup', 'pool_startup_time', ...
        'speedup_including_pool', 'speedup_excluding_pool', ...
        'closure_rel_error', 'failure_count_serial', ...
        'failure_count_parallel', 'equivalence_pass', 'backend_used', ...
        'recommendation'};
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

function write_md(path, pbench)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 50 closure parfor 真实 benchmark\n\n');
    fprintf(fid, '本 benchmark 会尝试使用真实 parallel pool；如果 pool 不可用，报告 legal reason。\n\n');
    fprintf(fid, '- `recommendation`: %s\n', char(pbench.recommendation));
    fprintf(fid, '- `reason`: %s\n', char(pbench.reason));
    fprintf(fid, '- `production_validated`: false\n\n');
    fprintf(fid, '| grid | workers | pool | serial | parfor excl pool | speedup excl pool | rel_error | pass | recommendation |\n');
    fprintf(fid, '| ---: | ---: | --- | ---: | ---: | ---: | ---: | --- | --- |\n');
    for k = 1:numel(pbench.rows)
        r = pbench.rows(k);
        fprintf(fid, '| %d | %d | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %s |\n', ...
            r.grid, r.worker_count, double(r.parallel_pool_available), ...
            r.serial_time, r.parallel_time_excluding_pool_startup, ...
            r.speedup_excluding_pool, r.closure_rel_error, ...
            double(r.equivalence_pass), char(r.recommendation));
    end
end

function row = empty_row()
    row = struct('grid', NaN, 'repeat_id', NaN, ...
        'requested_worker_count', NaN, 'worker_count', 0, ...
        'parallel_pool_available', false, 'reason', "", ...
        'serial_time', NaN, 'parallel_time_including_pool_startup', NaN, ...
        'parallel_time_excluding_pool_startup', NaN, ...
        'pool_startup_time', 0, 'speedup_including_pool', NaN, ...
        'speedup_excluding_pool', NaN, 'closure_rel_error', NaN, ...
        'failure_count_serial', NaN, 'failure_count_parallel', NaN, ...
        'equivalence_pass', false, 'backend_used', "", ...
        'recommendation', "");
end

function value = rel_l2(a, b)
    value = norm(a(:) - b(:), 2) ./ max(1, norm(a(:), 2));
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

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_closure_parfor_real_benchmark:OpenFailed', ...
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
