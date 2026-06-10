function spatial = BE2_spatial_contamination_check(opts)
%BE2_SPATIAL_CONTAMINATION_CHECK Small spatial-error diagnostic experiment.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = spatial_config(opts);
    ng = numel(cfg.n_list);
    results = cell(ng, 1);
    run_infos = cell(ng, 1);
    for k = 1:ng
        case_opts = cfg.opts;
        case_opts.Nx = cfg.n_list(k);
        case_opts.Ny = cfg.n_list(k);
        case_opts.ntime_Nx = cfg.n_list(k);
        case_opts.ntime_Ny = cfg.n_list(k);
        case_opts.ntime_T = cfg.T;
        case_opts.ntime_max_steps = cfg.ntime;
        [result, info] = BE2_run_ntime_doubling_case(cfg.ntime, case_opts);
        result.run_info = info;
        results{k} = result;
        run_infos{k} = info;
    end

    metrics = compare_spatial_results(results);
    success = cellfun(@(x) x.success, run_infos);
    q_margin = cellfun(@(x) get_info_field(x, 'q_margin_min', NaN), run_infos);
    div_after = cellfun(@(x) get_info_field(x, 'max_div_after_projection', NaN), run_infos);

    spatial = metrics;
    spatial.experiment_name = 'spatial_contamination_check';
    spatial.experiment_only = true;
    spatial.n_list = cfg.n_list;
    spatial.ntime = cfg.ntime;
    spatial.T = cfg.T;
    spatial.results = results;
    spatial.run_info = run_infos;
    spatial.solver_success = success;
    spatial.q_margin_min = min(q_margin);
    spatial.max_div_after_projection = max(div_after);
    spatial.spatial_contamination_conclusion = spatial_conclusion(spatial);
end

function cfg = spatial_config(user_opts)
    cfg = struct();
    cfg.n_list = get_option(user_opts, 'spatial_n_list', [15, 31]);
    cfg.n_list = cfg.n_list(:).';
    cfg.ntime = get_option(user_opts, 'spatial_ntime', get_option(user_opts, 'ntime_spatial', 128));
    cfg.T = get_option(user_opts, 'spatial_T', get_option(user_opts, 'T', 2.0e-3));
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'startup_policy', 'fft_first_order_startup'));
    cfg.opts = override_options(cfg.opts, user_opts);
    validate_config(cfg);
end

function validate_config(cfg)
    if numel(cfg.n_list) < 2 || any(cfg.n_list < 2)
        error('BE2_spatial_contamination_check:BadGridList', ...
            'spatial_n_list must contain at least two grid sizes >= 2.');
    end
    if cfg.ntime < 1 || cfg.ntime ~= round(cfg.ntime)
        error('BE2_spatial_contamination_check:BadNtime', ...
            'spatial_ntime must be a positive integer.');
    end
end

function metrics = compare_spatial_results(results)
    npair = numel(results) - 1;
    fields = {'q_l2', 'v_l2', 'vtilde_l2', 'p_zero_mean_l2', 'gradp_l2'};
    metrics = struct();
    for k = 1:numel(fields)
        metrics.(fields{k}) = NaN(1, npair);
    end
    metrics.valid = false(1, npair);
    for k = 1:npair
        coarse = results{k};
        fine = results{k + 1};
        if ~coarse.run_info.success || ~fine.run_info.success
            continue;
        end
        fine_on_coarse = resample_state_to_ops(fine, coarse.ops);
        err = state_diff_on_common_grid(fine_on_coarse, coarse, coarse.ops);
        for j = 1:numel(fields)
            metrics.(fields{j})(k) = err.(fields{j});
        end
        values = [metrics.q_l2(k), metrics.v_l2(k), metrics.vtilde_l2(k), ...
            metrics.p_zero_mean_l2(k), metrics.gradp_l2(k)];
        metrics.valid(k) = all(isfinite(values)) && all(values >= 0);
    end
end

function result_out = resample_state_to_ops(result_in, ops_to)
    result_out = result_in;
    result_out.state_final.q_cur = periodic_interp_field(result_in.state_final.q_cur, ...
        result_in.ops, ops_to);
    result_out.state_final.v_cur = periodic_interp_field(result_in.state_final.v_cur, ...
        result_in.ops, ops_to);
    result_out.state_final.p_cur = periodic_interp_field(result_in.state_final.p_cur, ...
        result_in.ops, ops_to);
    result_out.vtilde_final = periodic_interp_field(result_in.vtilde_final, ...
        result_in.ops, ops_to);
    result_out.ops = ops_to;
end

function err = state_diff_on_common_grid(a, b, ops)
    dq = a.state_final.q_cur - b.state_final.q_cur;
    dv = a.state_final.v_cur - b.state_final.v_cur;
    dvt = a.vtilde_final - b.vtilde_final;
    dp = a.state_final.p_cur - b.state_final.p_cur;
    dp = dp - mean(dp(:));
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    gradp = zeros(ops.Ny, ops.Nx, 2);
    gradp(:, :, 1) = dpx;
    gradp(:, :, 2) = dpy;
    err = struct();
    err.q_l2 = rms_norm(dq);
    err.v_l2 = rms_norm(dv);
    err.vtilde_l2 = rms_norm(dvt);
    err.p_zero_mean_l2 = rms_norm(dp);
    err.gradp_l2 = rms_norm(gradp);
end

function out = periodic_interp_field(field, ops_from, ops_to)
    if ops_from.Nx == ops_to.Nx && ops_from.Ny == ops_to.Ny
        out = field;
        return;
    end
    sz = size(field);
    if numel(sz) == 2
        ncomp = 1;
    else
        ncomp = sz(3);
    end
    out = zeros(ops_to.Ny, ops_to.Nx, ncomp);
    x_ext = [ops_from.x, ops_from.Lx];
    y_ext = [ops_from.y, ops_from.Ly];
    for c = 1:ncomp
        if ncomp == 1
            f = field;
        else
            f = field(:, :, c);
        end
        f_ext = [f, f(:, 1)];
        f_ext = [f_ext; f_ext(1, :)];
        out(:, :, c) = interp2(x_ext, y_ext, f_ext, ops_to.X, ops_to.Y, 'spline');
    end
    if numel(sz) == 2
        out = out(:, :, 1);
    end
end

function conclusion = spatial_conclusion(spatial)
    if ~all(spatial.solver_success) || ~all(spatial.valid)
        conclusion = 'unresolved';
    elseif numel(spatial.n_list) < 3
        if max([spatial.q_l2(:); spatial.v_l2(:)]) < 1.0e-8
            conclusion = 'space_error_small_for_n31';
        else
            conclusion = 'need_n63_confirmation';
        end
    else
        first = max([spatial.q_l2(1), spatial.v_l2(1)]);
        second = max([spatial.q_l2(end), spatial.v_l2(end)]);
        if second < 0.25 * max(first, eps)
            conclusion = 'space_error_small_for_n31';
        else
            conclusion = 'space_error_visible_at_n31';
        end
    end
end

function out = override_options(out, user_opts)
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
end

function value = get_info_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = rms_norm(x)
    value = sqrt(mean(x(:).^2));
end
