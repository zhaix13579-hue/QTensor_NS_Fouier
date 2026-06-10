function diffs = BE2_compute_adjacent_ntime_differences(results, opts)
%BE2_COMPUTE_ADJACENT_NTIME_DIFFERENCES Cauchy differences for adjacent ntime.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    results = normalize_results(results);
    n = numel(results);
    if n < 2
        error('BE2_compute_adjacent_ntime_differences:NeedTwoResults', ...
            'at least two results are required.');
    end
    ops = get_ops(results{1}, opts);
    m = n - 1;
    fields = metric_names();
    diffs = struct();
    for k = 1:numel(fields)
        diffs.(fields{k}) = NaN(1, m);
    end
    diffs.valid = false(1, m);
    diffs.ntime = NaN(1, m);
    diffs.ntime_fine = NaN(1, m);
    diffs.dt = NaN(1, m);
    diffs.dt_fine = NaN(1, m);
    diffs.warnings = cell(1, m);

    for k = 1:m
        coarse = results{k};
        fine = results{k + 1};
        diffs.ntime(k) = get_result_field(coarse, 'ntime', NaN);
        diffs.ntime_fine(k) = get_result_field(fine, 'ntime', NaN);
        diffs.dt(k) = get_result_field(coarse, 'dt', NaN);
        diffs.dt_fine(k) = get_result_field(fine, 'dt', NaN);
        if ~compatible_grid(coarse, fine)
            error('BE2_compute_adjacent_ntime_differences:GridMismatch', ...
                'adjacent ntime differences require identical spatial grids.');
        end
        if ~case_success(coarse) || ~case_success(fine)
            diffs.warnings{k} = 'one adjacent run failed';
            continue;
        end
        err = state_pair_difference(fine, coarse, ops, opts);
        for j = 1:numel(fields)
            diffs.(fields{j})(k) = err.(fields{j});
        end
        values = [diffs.q_l2(k), diffs.v_l2(k), diffs.vtilde_l2(k), ...
            diffs.combined_qv_l2(k), diffs.p_zero_mean_l2(k), diffs.gradp_l2(k)];
        diffs.valid(k) = all(isfinite(values)) && all(values >= 0);
        if ~diffs.valid(k)
            diffs.warnings{k} = 'nonfinite adjacent difference';
        end
    end
end

function err = state_pair_difference(fine, coarse, ops, opts)
    sf = fine.state_final;
    sc = coarse.state_final;
    dq = sf.q_cur - sc.q_cur;
    dv = sf.v_cur - sc.v_cur;
    dvt = get_vtilde(fine) - get_vtilde(coarse);
    dp = sf.p_cur - sc.p_cur;
    dp = dp - mean(dp(:));
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    gradp = zeros(ops.Ny, ops.Nx, 2);
    gradp(:, :, 1) = dpx;
    gradp(:, :, 2) = dpy;

    err = struct();
    err.q_l2 = rms_norm(dq);
    err.v_l2 = rms_norm(dv);
    err.vtilde_l2 = rms_norm(dvt);
    err.combined_qv_l2 = sqrt(err.q_l2.^2 + err.v_l2.^2);
    err.p_zero_mean_l2 = rms_norm(dp);
    err.gradp_l2 = rms_norm(gradp);
    if isfield(opts, 'debug_include_pressure_in_combined') && opts.debug_include_pressure_in_combined
        error('BE2_compute_adjacent_ntime_differences:PressureInCombinedForbidden', ...
            'pressure must not enter the primary combined_qv_l2 metric.');
    end
end

function results = normalize_results(results)
    if isstruct(results)
        results = num2cell(results);
    end
    if ~iscell(results)
        error('BE2_compute_adjacent_ntime_differences:BadResults', ...
            'results must be a cell array or struct array.');
    end
end

function ops = get_ops(result, opts)
    if isstruct(result) && isfield(result, 'ops') && ~isempty(result.ops)
        ops = result.ops;
    elseif isstruct(opts) && isfield(opts, 'ops') && ~isempty(opts.ops)
        ops = opts.ops;
    else
        error('BE2_compute_adjacent_ntime_differences:MissingOps', ...
            'ops are required for pressure-gradient diagnostics.');
    end
end

function tf = compatible_grid(a, b)
    tf = get_result_field(a, 'Nx', NaN) == get_result_field(b, 'Nx', NaN) && ...
        get_result_field(a, 'Ny', NaN) == get_result_field(b, 'Ny', NaN);
end

function tf = case_success(result)
    tf = true;
    if isfield(result, 'run_info') && isstruct(result.run_info) && ...
            isfield(result.run_info, 'success')
        tf = logical(result.run_info.success);
    elseif isfield(result, 'success')
        tf = logical(result.success);
    end
end

function vtilde = get_vtilde(result)
    if isfield(result, 'vtilde_final') && ~isempty(result.vtilde_final)
        vtilde = result.vtilde_final;
    elseif isfield(result.state_final, 'v_tilde_new') && ~isempty(result.state_final.v_tilde_new)
        vtilde = result.state_final.v_tilde_new;
    else
        vtilde = result.state_final.v_cur;
    end
end

function fields = metric_names()
    fields = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'gradp_l2'};
end

function value = get_result_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = rms_norm(x)
    value = sqrt(mean(x(:).^2));
end
