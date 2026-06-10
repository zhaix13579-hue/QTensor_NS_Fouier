function pbench32 = BE2_closure_parfor_n32_benchmark(opts)
%BE2_CLOSURE_PARFOR_N32_BENCHMARK Benchmark strict closure parfor near n=32.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    grids = get_value(opts, 'grid_list', [16, 32]);
    workers = get_value(opts, 'worker_list', [2, 4]);
    repeat_count = get_value(opts, 'repeat_count', 2);
    close_pool_after = get_value(opts, 'close_pool_after', true);
    runtime_cap_seconds = get_value(opts, 'runtime_cap_seconds', 1200);
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round51');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    rows = repmat(empty_row(), max(1, numel(grids) * numel(workers) * ...
        repeat_count), 1);
    idx = 0;
    t_all = tic;
    for w = 1:numel(workers)
        for g = 1:numel(grids)
            for r = 1:repeat_count
                if toc(t_all) > runtime_cap_seconds
                    break;
                end
                idx = idx + 1;
                rows(idx) = run_one(grids(g), workers(w), r, opts);
            end
        end
        if close_pool_after
            pool = gcp('nocreate');
            if ~isempty(pool)
                delete(pool);
            end
        end
    end
    rows = rows(1:idx);

    pbench32 = struct();
    pbench32.rows = rows;
    pbench32.grid = [rows.grid];
    pbench32.worker_count = [rows.worker_count];
    pbench32.serial_time = [rows.serial_time];
    pbench32.parallel_time_including_pool_startup = ...
        [rows.parallel_time_including_pool_startup];
    pbench32.parallel_time_excluding_pool_startup = ...
        [rows.parallel_time_excluding_pool_startup];
    pbench32.pool_startup_time = [rows.pool_startup_time];
    pbench32.speedup_including_pool = [rows.speedup_including_pool];
    pbench32.speedup_excluding_pool = [rows.speedup_excluding_pool];
    pbench32.closure_rel_error = [rows.closure_rel_error];
    pbench32.M_l2 = [rows.M_l2];
    pbench32.M_inv_l2 = [rows.M_inv_l2];
    pbench32.m4P_l2 = [rows.m4P_l2];
    pbench32.B_l2 = [rows.B_l2];
    pbench32.failure_count_serial = [rows.failure_count_serial];
    pbench32.failure_count_parallel = [rows.failure_count_parallel];
    pbench32.parallel_pool_available = any([rows.parallel_pool_available]);
    pbench32.recommendation = recommendation_from_rows(rows);
    pbench32.reason = reason_from_rows(rows);
    pbench32.physical_target_n = max(grids) - 1;
    pbench32.code_grid_Nx = max(grids);
    pbench32.code_grid_Ny = max(grids);
    pbench32.interface_note = ...
        "物理目标 n=31 对应代码接口 Nx=Ny=32，即 32x32 Fourier grid。";
    pbench32.pressure_diagnostic_only = true;
    pbench32.production_validated = false;
    pbench32.summary_paths = write_reports(pbench32, out_dir);
end

function row = run_one(n, workers, repeat_id, opts)
    base = BE2_make_periodic_solver_options(struct('Nx', n, 'Ny', n, ...
        'initial_case', get_value(opts, 'initial_case', ...
        "case_03_mixed_qv_smooth")));
    ops = BE2_periodic_operators(n, n, base.Lx, base.Ly);
    params = BE2_periodic_params_from_options(base);
    state0 = BE2_make_periodic_initial_state(ops, params, base);
    qbar = BE2_compute_qbar(state0.q_cur, state0.q_prev, base);

    serial_opts = base;
    serial_opts.use_closure_parfor = false;
    serial_opts.closure_parallel_backend = "serial";
    t_serial = tic;
    [serial, serial_info] = BE2_closure_solve_from_q_parfor_strict( ...
        qbar, serial_opts);
    serial_time = toc(t_serial);

    par_opts = base;
    par_opts.use_closure_parfor = true;
    par_opts.closure_parallel_backend = "parfor";
    par_opts.closure_parfor_num_workers = workers;
    par_opts.closure_parfor_start_pool_if_missing = get_value(opts, ...
        'closure_parfor_start_pool_if_missing', true);
    par_opts.closure_parfor_include_pool_startup_time = true;
    [parallel, parallel_info] = BE2_closure_solve_from_q_parfor_strict( ...
        qbar, par_opts);
    parallel_excluding_pool = max(parallel_info.total_time - ...
        parallel_info.parpool_startup_time, eps);
    parallel_including_pool = parallel_info.total_time;

    errM = rel_l2(serial.M, parallel.M);
    errMi = rel_l2(serial.M_inv, parallel.M_inv);
    errN = rel_l2(serial.N, parallel.N);
    errB = errN;
    rel = max([errM, errMi, errN, errB]);
    equivalent = rel <= 1.0e-12 && ...
        serial_info.closure_failure_count == ...
        parallel_info.closure_failure_count;

    row = empty_row();
    row.grid = n;
    row.repeat_id = repeat_id;
    row.requested_worker_count = workers;
    row.worker_count = parallel_info.worker_count;
    row.parallel_pool_available = parallel_info.parallel_pool_available;
    row.reason = parallel_info.reason;
    row.serial_time = serial_time;
    row.parallel_time_excluding_pool_startup = parallel_excluding_pool;
    row.pool_startup_time = parallel_info.parpool_startup_time;
    row.parallel_time_including_pool_startup = parallel_including_pool;
    row.speedup_excluding_pool = serial_time ./ max(parallel_excluding_pool, eps);
    row.speedup_including_pool = serial_time ./ ...
        max(row.parallel_time_including_pool_startup, eps);
    row.closure_rel_error = rel;
    row.M_l2 = errM;
    row.M_inv_l2 = errMi;
    row.m4P_l2 = errN;
    row.B_l2 = errB;
    row.failure_count_serial = serial_info.closure_failure_count;
    row.failure_count_parallel = parallel_info.closure_failure_count;
    row.equivalence_pass = equivalent;
    row.backend_used = parallel_info.backend_used;
    row.recommendation = recommendation_one(row);
end

function rec = recommendation_one(row)
    if ~row.parallel_pool_available
        rec = "parallel_pool_unavailable";
    elseif ~row.equivalence_pass
        rec = "do_not_recommend";
    elseif row.speedup_excluding_pool > 1.2
        rec = "recommend_for_medium_large_opt_in";
    elseif row.speedup_including_pool < 1 && row.speedup_excluding_pool > 1
        rec = "long_run_or_persistent_pool_only";
    elseif row.speedup_excluding_pool < 1
        rec = "keep_experimental_overhead_dominant";
    else
        rec = "inconclusive_keep_opt_in";
    end
end

function rec = recommendation_from_rows(rows)
    if isempty(rows)
        rec = "no_rows";
        return;
    end
    recs = string({rows.recommendation});
    if any(recs == "do_not_recommend")
        rec = "do_not_recommend";
    elseif any(recs == "recommend_for_medium_large_opt_in")
        rec = "recommend_for_medium_large_opt_in";
    elseif all(recs == "parallel_pool_unavailable")
        rec = "parallel_pool_unavailable";
    else
        rec = "keep_experimental";
    end
end

function reason = reason_from_rows(rows)
    if isempty(rows)
        reason = "no_rows";
        return;
    end
    reasons = string({rows.reason});
    reason = string(strjoin(unique(reasons), "+"));
end

function paths = write_reports(pbench32, out_dir)
    paths = struct();
    paths.csv = fullfile(out_dir, 'closure_parfor_n32_benchmark.csv');
    paths.md = fullfile(out_dir, 'closure_parfor_n32_benchmark.md');
    write_csv(paths.csv, pbench32.rows);
    write_md(paths.md, pbench32);
end

function write_csv(path, rows)
    fields = {'grid', 'repeat_id', 'requested_worker_count', ...
        'worker_count', 'parallel_pool_available', 'reason', ...
        'serial_time', 'parallel_time_including_pool_startup', ...
        'parallel_time_excluding_pool_startup', 'pool_startup_time', ...
        'speedup_including_pool', 'speedup_excluding_pool', ...
        'closure_rel_error', 'M_l2', 'M_inv_l2', 'm4P_l2', ...
        'B_l2', 'failure_count_serial', 'failure_count_parallel', ...
        'equivalence_pass', 'backend_used', 'recommendation'};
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

function write_md(path, pbench32)
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 51 closure/M4tensor n≈32 parfor benchmark\n\n');
    fprintf(fid, '本 benchmark 使用严格逐点 closure parfor 路径；单点仍调用原 `M4tensor_Q`、BFGS 和 Wolfe LineSearch。\n\n');
    fprintf(fid, '- `recommendation`: %s\n', char(pbench32.recommendation));
    fprintf(fid, '- `reason`: %s\n', char(pbench32.reason));
    fprintf(fid, '- `interface_note`: %s\n', char(pbench32.interface_note));
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n\n');
    fprintf(fid, '| grid | workers | pool | serial | parfor excl pool | speedup excl pool | rel_error | pass | recommendation |\n');
    fprintf(fid, '| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |\n');
    for k = 1:numel(pbench32.rows)
        r = pbench32.rows(k);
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
        'M_l2', NaN, 'M_inv_l2', NaN, 'm4P_l2', NaN, ...
        'B_l2', NaN, 'failure_count_serial', NaN, ...
        'failure_count_parallel', NaN, 'equivalence_pass', false, ...
        'backend_used', "", 'recommendation', "");
end

function value = rel_l2(a, b)
    value = norm(a(:) - b(:), 2) ./ max(1, norm(a(:), 2));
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

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_closure_parfor_n32_benchmark:OpenFailed', ...
            'could not open %s.', path);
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
