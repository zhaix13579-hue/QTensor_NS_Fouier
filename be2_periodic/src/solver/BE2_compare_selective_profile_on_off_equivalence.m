function eqprof = BE2_compare_selective_profile_on_off_equivalence(opts)
%BE2_COMPARE_SELECTIVE_PROFILE_ON_OFF_EQUIVALENCE Compare selected profile.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    if isfield(opts, 'profile') && isstruct(opts.profile)
        profile = opts.profile;
    else
        default_stats = struct('speedup_mean', 2, ...
            'equivalence_pass_rate', 1);
        profile = BE2_make_selective_performance_profile(default_stats, ...
            struct(), opts);
    end
    grids = get_value(opts, 'grid_levels', [4, 8, 16]);
    rows = repmat(empty_row(), numel(grids), 1);
    for k = 1:numel(grids)
        rows(k) = run_grid(grids(k), profile, opts);
    end
    eqprof = struct();
    eqprof.profile_name = profile.name;
    eqprof.profile_flags = profile.flags;
    eqprof.rows = rows;
    eqprof.grid_levels = [rows.grid];
    eqprof.q_l2 = [rows.q_l2];
    eqprof.v_l2 = [rows.v_l2];
    eqprof.combined_qv_l2 = [rows.combined_qv_l2];
    eqprof.p_zero_mean_l2 = [rows.p_zero_mean_l2];
    eqprof.equivalence_pass = [rows.equivalence_pass];
    eqprof.success = all(eqprof.equivalence_pass);
    eqprof.reason = ternary(eqprof.success, ...
        "selective_profile_equivalent", ...
        "selective_profile_difference_exceeded");
    eqprof.pressure_diagnostic_only = true;
    eqprof.production_validated = false;
    eqprof.summary_path = write_report(eqprof, opts);
end

function row = run_grid(n, profile, opts)
    raw = opts;
    raw.Nx = n;
    raw.Ny = n;
    raw.num_steps = get_value(opts, 'num_steps', 3);
    raw.T = [];
    raw.save_lightweight = false;
    raw.save_restart_history = true;
    raw.profile_runtime = false;
    raw.profile_fine_grained = false;

    base_case = struct('name', "baseline", 'flags', strings(0, 1));
    prof_case = struct('name', profile.name, 'flags', profile.flags);
    [base_state, base_success, base_reason] = run_case(raw, base_case);
    [prof_state, prof_success, prof_reason] = run_case(raw, prof_case);
    tol = tolerance_for_grid(n, opts);

    row = empty_row();
    row.grid = n;
    row.tolerance = tol;
    row.baseline_success = base_success;
    row.profile_success = prof_success;
    if base_success && prof_success
        row.q_l2 = l2diff(prof_state.q_cur, base_state.q_cur);
        row.v_l2 = l2diff(prof_state.v_cur, base_state.v_cur);
        row.combined_qv_l2 = sqrt(row.q_l2.^2 + row.v_l2.^2);
        row.p_zero_mean_l2 = l2diff(zero_mean(prof_state.p_cur), ...
            zero_mean(base_state.p_cur));
    end
    row.equivalence_pass = base_success && prof_success && ...
        row.q_l2 <= tol && row.v_l2 <= tol && row.combined_qv_l2 <= tol;
    row.reason = ternary(row.equivalence_pass, "equivalent", ...
        string(base_reason) + "|" + string(prof_reason));
end

function [state, success, reason] = run_case(raw, case_def)
    opts = BE2_configure_round49_optimization_case(raw, case_def);
    [result, info] = BE2_run_periodic_case(opts);
    state = result.final_state;
    success = logical(info.success);
    reason = string(info.reason);
end

function tol = tolerance_for_grid(n, opts)
    if n >= 16
        tol = get_value(opts, 'large_grid_tolerance', 1.0e-10);
    else
        tol = get_value(opts, 'equivalence_tol', 1.0e-12);
    end
end

function row = empty_row()
    row = struct('grid', NaN, 'baseline_success', false, ...
        'profile_success', false, 'q_l2', NaN, 'v_l2', NaN, ...
        'combined_qv_l2', NaN, 'p_zero_mean_l2', NaN, ...
        'equivalence_pass', false, 'tolerance', NaN, 'reason', "");
end

function path = write_report(eqprof, opts)
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round50');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'selective_profile_equivalence.md');
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 50 选择性 profile 等价性\n\n');
    fprintf(fid, 'Pressure 仅作为诊断量，不进入 primary q/v combined norm。\n\n');
    fprintf(fid, '- `profile_name`: %s\n', char(eqprof.profile_name));
    fprintf(fid, '- `reason`: %s\n', char(eqprof.reason));
    fprintf(fid, '- `production_validated`: false\n\n');
    fprintf(fid, '| grid | q_l2 | v_l2 | combined_qv_l2 | p_zero_mean_l2 | tolerance | pass |\n');
    fprintf(fid, '| ---: | ---: | ---: | ---: | ---: | ---: | --- |\n');
    for k = 1:numel(eqprof.rows)
        r = eqprof.rows(k);
        fprintf(fid, '| %d | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g |\n', ...
            r.grid, r.q_l2, r.v_l2, r.combined_qv_l2, ...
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
        error('BE2_compare_selective_profile_on_off_equivalence:OpenFailed', ...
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
