function eq = BE2_compare_round49_optimization_on_off_equivalence(opts)
%BE2_COMPARE_ROUND49_OPTIMIZATION_ON_OFF_EQUIVALENCE Compare opt-in flags.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 4);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.num_steps = get_value(raw, 'num_steps', 3);
    raw.T = [];
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.save_lightweight = false;
    raw.save_restart_history = true;
    raw.profile_runtime = false;
    raw.profile_fine_grained = false;

    base_cases = BE2_round49_optimization_cases();
    single_cases = base_cases(1:end - 1);
    rows = repmat(empty_row(), numel(single_cases), 1);
    final_states = cell(numel(single_cases), 1);
    for k = 1:numel(single_cases)
        [rows(k), final_states{k}] = run_one_case(raw, single_cases(k));
    end
    rows = add_equivalence(rows, final_states, final_states{1}, raw);

    safe_flags = strings(0, 1);
    for k = 2:numel(single_cases)
        if rows(k).equivalence_pass
            safe_flags = [safe_flags; string(single_cases(k).flags(:))]; %#ok<AGROW>
        end
    end
    combined = BE2_round49_optimization_cases(safe_flags);
    [combined_row, combined_state] = run_one_case(raw, combined(end));
    combined_row = add_equivalence(combined_row, {combined_state}, ...
        final_states{1}, raw);
    rows = [rows; combined_row];

    closure_audit = BE2_closure_parfor_equivalence_audit(struct('Nx', ...
        raw.Nx, 'Ny', raw.Ny, 'closure_parallel_backend', "parfor"));
    pointwise_audit = BE2_jvp_pointwise_block_equivalence_audit(struct( ...
        'Nx', raw.Nx, 'Ny', raw.Ny));
    rows = attach_subpath_errors(rows, closure_audit, pointwise_audit);

    eq = struct();
    eq.Nx = raw.Nx;
    eq.Ny = raw.Ny;
    eq.num_steps = raw.num_steps;
    eq.cases = string({rows.name});
    eq.rows = rows;
    eq.success_flags = [rows.success];
    eq.q_l2 = [rows.q_l2];
    eq.v_l2 = [rows.v_l2];
    eq.combined_qv_l2 = [rows.combined_qv_l2];
    eq.p_zero_mean_l2 = [rows.p_zero_mean_l2];
    eq.jvp_rel_error = [rows.jvp_rel_error];
    eq.closure_rel_error = [rows.closure_rel_error];
    eq.equivalence_pass = [rows.equivalence_pass];
    eq.safe_combined_flags = safe_flags;
    eq.all_single_flags_equivalent = all([rows(2:end - 1).equivalence_pass]);
    eq.combined_safe_flags_equivalent = rows(end).equivalence_pass;
    eq.tolerance = get_value(raw, 'equivalence_tol', 1.0e-12);
    eq.jvp_tolerance = 1.0e-10;
    eq.reason = choose_reason(eq);
    eq.success = eq.combined_safe_flags_equivalent && ...
        all([rows.success]) && eq.all_single_flags_equivalent;
    eq.closure_audit = closure_audit;
    eq.pointwise_audit = pointwise_audit;
    eq.pressure_diagnostic_only = true;
    eq.production_validated = false;
    eq.summary_path = write_equivalence_report(eq, raw);
end

function [row, final_state] = run_one_case(raw, case_def)
    case_opts = BE2_configure_round49_optimization_case(raw, case_def);
    [result, info] = BE2_run_periodic_case(case_opts);
    row = empty_row();
    row.name = string(case_def.name);
    row.enabled_flags = string(case_def.flags);
    row.success = logical(info.success);
    row.reason = string(info.reason);
    row.num_steps_completed = info.num_steps_completed;
    final_state = result.final_state;
end

function rows = add_equivalence(rows, states, base, opts)
    tol = get_value(opts, 'equivalence_tol', 1.0e-12);
    for k = 1:numel(rows)
        if rows(k).success && isstruct(states{k}) && isfield(base, 'q_cur')
            rows(k).q_l2 = l2diff(states{k}.q_cur, base.q_cur);
            rows(k).v_l2 = l2diff(states{k}.v_cur, base.v_cur);
            rows(k).combined_qv_l2 = sqrt(rows(k).q_l2.^2 + ...
                rows(k).v_l2.^2);
            rows(k).p_zero_mean_l2 = l2diff(zero_mean(states{k}.p_cur), ...
                zero_mean(base.p_cur));
        end
        rows(k).equivalence_pass = rows(k).success && ...
            rows(k).q_l2 <= tol && rows(k).v_l2 <= tol && ...
            rows(k).combined_qv_l2 <= tol;
    end
end

function rows = attach_subpath_errors(rows, closure_audit, pointwise_audit)
    for k = 1:numel(rows)
        flags = string(rows(k).enabled_flags);
        if any(flags == "closure_parfor")
            rows(k).closure_rel_error = max([closure_audit.M_l2, ...
                closure_audit.M_inv_l2, closure_audit.m4P_l2, ...
                closure_audit.B_l2]);
            rows(k).closure_backend_reason = string(closure_audit.reason);
        else
            rows(k).closure_rel_error = 0;
            rows(k).closure_backend_reason = "not_applicable";
        end
        if any(flags == "pointwise_tensor_block_jvp") || ...
                any(flags == "newton_local_jvp_cache") || ...
                any(flags == "gmres_shape_buffers")
            rows(k).jvp_rel_error = pointwise_audit.jvp_rel_error;
        else
            rows(k).jvp_rel_error = 0;
        end
    end
end

function reason = choose_reason(eq)
    if ~all(eq.success_flags)
        reason = "round49_case_run_failed";
    elseif ~eq.all_single_flags_equivalent
        reason = "some_optimizations_not_equivalent";
    elseif ~eq.combined_safe_flags_equivalent
        reason = "combined_safe_flags_not_equivalent";
    else
        reason = "round49_optimizations_equivalent";
    end
end

function row = empty_row()
    row = struct('name', "", 'enabled_flags', strings(0, 1), ...
        'success', false, 'reason', "", 'num_steps_completed', 0, ...
        'q_l2', NaN, 'v_l2', NaN, 'combined_qv_l2', NaN, ...
        'p_zero_mean_l2', NaN, 'jvp_rel_error', NaN, ...
        'closure_rel_error', NaN, 'equivalence_pass', false, ...
        'closure_backend_reason', "");
end

function path = write_equivalence_report(eq, opts)
    export_dir = get_value(opts, 'export_dir', default_export_dir());
    out_dir = fullfile(export_dir, 'round49');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    path = fullfile(out_dir, 'combined_optimization_equivalence.md');
    fid = open_file(path);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 49 Combined Optimization Equivalence\n\n');
    fprintf(fid, 'Pressure is diagnostic-only. Production validated is false.\n\n');
    fprintf(fid, '- `reason`: %s\n', char(eq.reason));
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n\n');
    fprintf(fid, '| case | enabled_flags | success | equivalent | q_l2 | v_l2 | combined_qv_l2 | p_zero_mean_l2 | jvp_rel_error | closure_rel_error | reason |\n');
    fprintf(fid, '| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |\n');
    for k = 1:numel(eq.rows)
        r = eq.rows(k);
        fprintf(fid, '| %s | %s | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %.16g | %s |\n', ...
            char(r.name), char(join_flags(r.enabled_flags)), ...
            double(r.success), double(r.equivalence_pass), r.q_l2, ...
            r.v_l2, r.combined_qv_l2, r.p_zero_mean_l2, ...
            r.jvp_rel_error, r.closure_rel_error, char(r.reason));
    end
end

function value = l2diff(a, b)
    d = double(a) - double(b);
    value = sqrt(mean(d(:).^2));
end

function p = zero_mean(p)
    p = p - mean(p(:));
end

function text = join_flags(flags)
    flags = string(flags);
    flags = flags(strlength(flags) > 0);
    if isempty(flags)
        text = "none";
    else
        text = strjoin(cellstr(flags(:).'), '+');
    end
end

function fid = open_file(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_compare_round49_optimization_on_off_equivalence:OpenFailed', ...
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
