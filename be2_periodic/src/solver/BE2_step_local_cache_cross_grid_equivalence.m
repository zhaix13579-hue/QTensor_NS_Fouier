function eq = BE2_step_local_cache_cross_grid_equivalence(opts)
%BE2_STEP_LOCAL_CACHE_CROSS_GRID_EQUIVALENCE Compare cache off/on by grid.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    grids = get_value(opts, 'grid_levels', [4, 8, 16]);
    rows = repmat(empty_row(), numel(grids), 1);
    for k = 1:numel(grids)
        rows(k) = run_grid(grids(k), opts);
    end
    eq = struct();
    eq.grid_levels = [rows.grid];
    eq.rows = rows;
    eq.q_l2 = [rows.q_l2];
    eq.v_l2 = [rows.v_l2];
    eq.combined_qv_l2 = [rows.combined_qv_l2];
    eq.p_zero_mean_l2 = [rows.p_zero_mean_l2];
    eq.equivalence_pass = [rows.equivalence_pass];
    eq.tolerance = [rows.tolerance];
    eq.failure_reason = string({rows.failure_reason});
    eq.success = all(eq.equivalence_pass);
    eq.reason = ternary(eq.success, "step_local_cache_cross_grid_equivalent", ...
        "step_local_cache_cross_grid_difference_exceeded");
    eq.pressure_diagnostic_only = true;
    eq.production_validated = false;
    eq.summary_path = write_report(eq, opts);
end

function row = run_grid(n, opts)
    raw = opts;
    raw.Nx = n;
    raw.Ny = n;
    raw.num_steps = get_num_steps(n, opts);
    raw.T = [];
    raw.save_lightweight = false;
    raw.save_restart_history = true;
    raw.profile_runtime = false;
    raw.profile_fine_grained = false;
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");

    base_case = struct('name', "baseline", 'flags', strings(0, 1));
    cache_case = struct('name', "step_local_cache_only", ...
        'flags', ["step_local_closure_cache", ...
        "step_local_derivative_cache"]);
    [base_state, base_success, base_reason] = run_case(raw, base_case);
    [cache_state, cache_success, cache_reason] = run_case(raw, cache_case);
    tol = tolerance_for_grid(n, opts);

    row = empty_row();
    row.grid = n;
    row.num_steps = raw.num_steps;
    row.tolerance = tol;
    row.baseline_success = base_success;
    row.cache_success = cache_success;
    if base_success && cache_success
        row.q_l2 = l2diff(cache_state.q_cur, base_state.q_cur);
        row.v_l2 = l2diff(cache_state.v_cur, base_state.v_cur);
        row.combined_qv_l2 = sqrt(row.q_l2.^2 + row.v_l2.^2);
        row.p_zero_mean_l2 = l2diff(zero_mean(cache_state.p_cur), ...
            zero_mean(base_state.p_cur));
    end
    row.equivalence_pass = base_success && cache_success && ...
        row.q_l2 <= tol && row.v_l2 <= tol && row.combined_qv_l2 <= tol;
    if row.equivalence_pass
        row.failure_reason = "none";
    else
        row.failure_reason = string(base_reason) + "|" + string(cache_reason);
    end
end

function [state, success, reason] = run_case(raw, case_def)
    opts = BE2_configure_round49_optimization_case(raw, case_def);
    [result, info] = BE2_run_periodic_case(opts);
    state = result.final_state;
    success = logical(info.success);
    reason = string(info.reason);
end

function nsteps = get_num_steps(n, opts)
    if isstruct(opts) && isfield(opts, 'num_steps_by_grid') && ...
            ~isempty(opts.num_steps_by_grid)
        source = opts.num_steps_by_grid;
        if isa(source, 'containers.Map') && isKey(source, n)
            nsteps = source(n);
            return;
        elseif isstruct(source)
            key = sprintf('n%d', n);
            if isfield(source, key)
                nsteps = source.(key);
                return;
            end
        end
    end
    nsteps = get_value(opts, 'num_steps', 3);
end

function tol = tolerance_for_grid(n, opts)
    if n >= 16
        tol = get_value(opts, 'large_grid_tolerance', 1.0e-10);
    else
        tol = get_value(opts, 'equivalence_tol', 1.0e-12);
    end
end

function row = empty_row()
    row = struct('grid', NaN, 'num_steps', NaN, 'baseline_success', false, ...
        'cache_success', false, 'q_l2', NaN, 'v_l2', NaN, ...
        'combined_qv_l2', NaN, 'p_zero_mean_l2', NaN, ...
        'equivalence_pass', false, 'tolerance', NaN, ...
        'failure_reason', "");
end

function path = write_report(eq, opts)
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round50');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'step_local_cache_cross_grid_equivalence.md');
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 50 step-local cache 跨网格等价性\n\n');
    fprintf(fid, 'Pressure 仅作为诊断量，不进入 primary q/v combined norm。\n\n');
    fprintf(fid, '- `reason`: %s\n', char(eq.reason));
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n\n');
    fprintf(fid, '| grid | num_steps | q_l2 | v_l2 | combined_qv_l2 | p_zero_mean_l2 | tolerance | pass |\n');
    fprintf(fid, '| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |\n');
    for k = 1:numel(eq.rows)
        r = eq.rows(k);
        fprintf(fid, '| %d | %d | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g |\n', ...
            r.grid, r.num_steps, r.q_l2, r.v_l2, r.combined_qv_l2, ...
            r.p_zero_mean_l2, r.tolerance, double(r.equivalence_pass));
    end
end

function value = l2diff(a, b)
    d = double(a) - double(b);
    value = sqrt(mean(d(:).^2));
end

function p = zero_mean(p)
    p = p - mean(p(:));
end

function out = ternary(cond, a, b)
    if cond
        out = a;
    else
        out = b;
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_step_local_cache_cross_grid_equivalence:OpenFailed', ...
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
