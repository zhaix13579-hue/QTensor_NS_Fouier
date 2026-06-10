function audit = BE2_full_parameter_startup_one_step_L2_audit(opts)
%BE2_FULL_PARAMETER_STARTUP_ONE_STEP_L2_AUDIT Full-parameter startup L2 audit.
%   Experiment-only one-step comparison against full continuous-forced
%   manufactured exact fields.  Primary conclusions use only q/v/combined L2.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = audit_config(opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, cfg.Lx, cfg.Ly);
    n = numel(cfg.dt_list);

    errors = init_error_series(n);
    q_margin_lower = NaN(1, n);
    div_after = NaN(1, n);
    residual_ratio = NaN(1, n);
    solver_success = false(1, n);
    startup_infos = cell(1, n);

    for k = 1:n
        dt = cfg.dt_list(k);
        params = make_params(dt);
        exact0 = BE2_manufactured_qv_solution(cfg.t0, ops, params, cfg.opts);
        state0 = struct('q_cur', exact0.q, 'v_cur', exact0.v, ...
            'p_cur', exact0.p, 't_cur', cfg.t0, 'step', 0);

        step_opts = cfg.opts;
        step_opts.startup_policy = 'full_parameter_first_order_startup';
        step_opts.step1_forcing = BE2_continuous_forcing_full_be2_terms( ...
            cfg.t0 + dt, ops, params, step_opts);
        [state1, info] = BE2_apply_startup_policy(state0, ops, params, step_opts);
        startup_infos{k} = info;

        err = one_step_errors(state1, cfg.t0, dt, ops, params, step_opts);
        errors = set_error_series(errors, err, k);
        q_margin_lower(k) = err.q_margin.min_distance_to_lower;
        div_after(k) = err.div_v_l2;
        residual_ratio(k) = numeric_field(info, 'residual_reduction_ratio', NaN);
        solver_success(k) = startup_success_flag(info);
    end

    orders = BE2_estimate_temporal_order(errors, cfg.dt_list);

    audit = struct();
    audit.experiment_name = 'full_parameter_startup_one_step_L2_audit';
    audit.experiment_only = true;
    audit.model = 'full_be2_continuous_forced';
    audit.startup_policy = 'full_parameter_first_order_startup';
    audit.Nx = cfg.Nx;
    audit.Ny = cfg.Ny;
    audit.t0 = cfg.t0;
    audit.dt_list = cfg.dt_list;
    audit.errors = errors;
    audit.q_l2_errors = errors.q_l2;
    audit.v_l2_errors = errors.v_l2;
    audit.vtilde_l2_errors = errors.vtilde_l2;
    audit.combined_qv_l2_errors = errors.combined_qv_l2;
    audit.p_zero_mean_l2_errors = errors.p_zero_mean_l2;
    audit.gradp_l2_errors = errors.gradp_l2;
    audit.orders = orders;
    audit.q_l2_orders = get_order_field(orders, 'q_l2');
    audit.v_l2_orders = get_order_field(orders, 'v_l2');
    audit.vtilde_l2_orders = get_order_field(orders, 'vtilde_l2');
    audit.combined_qv_l2_orders = get_order_field(orders, 'combined_qv_l2');
    audit.pressure_diagnostic_orders = struct('p_zero_mean_l2', ...
        get_order_field(orders, 'p_zero_mean_l2'), 'gradp_l2', ...
        get_order_field(orders, 'gradp_l2'));
    audit.q_margin = struct('min_distance_to_lower', min(q_margin_lower), ...
        'per_dt_distance_to_lower', q_margin_lower);
    audit.div_after_projection = div_after;
    audit.max_div_after_projection = max(div_after);
    audit.solver_success = solver_success;
    audit.max_residual_reduction_ratio = max(residual_ratio);
    audit.startup_infos = startup_infos;
    audit.conclusion = choose_conclusion(audit, cfg);
    audit.notes = make_notes(audit);
end

function cfg = audit_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'full_parameter_startup_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'full_parameter_startup_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.Lx = get_option(user_opts, 'Lx', 2*pi);
    cfg.Ly = get_option(user_opts, 'Ly', 2*pi);
    cfg.t0 = get_option(user_opts, 'full_parameter_startup_t0', get_option(user_opts, 't0', 0.0));
    cfg.dt_list = get_option(user_opts, 'full_parameter_startup_dt_list', ...
        get_option(user_opts, 'dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    cfg.dt_list = cfg.dt_list(:).';
    cfg.roundoff_floor = get_option(user_opts, 'full_parameter_startup_roundoff_floor', 1.0e-12);
    cfg.opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3, ...
        'gmres_tol', 1.0e-10, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-12, ...
        'q_boundary_warning_margin', 1.0e-3));
    cfg.opts = override_options(cfg.opts, user_opts);
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_full_parameter_startup_one_step_L2_audit:GridTooLarge', ...
            'startup L2 audit is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.dt_list) < 3 || any(cfg.dt_list <= 0)
        error('BE2_full_parameter_startup_one_step_L2_audit:BadDtList', ...
            'dt_list must contain at least three positive values.');
    end
end

function params = make_params(dt)
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
end

function errors = init_error_series(n)
    fields = {'q_l2', 'v_l2', 'vtilde_l2', 'combined_qv_l2', ...
        'p_zero_mean_l2', 'gradp_l2', 'div_v_l2'};
    errors = struct();
    for k = 1:numel(fields)
        errors.(fields{k}) = NaN(1, n);
    end
end

function err = one_step_errors(state1, t0, dt, ops, params, opts)
    exact0 = BE2_manufactured_qv_solution(t0, ops, params, opts);
    exact1 = BE2_manufactured_qv_solution(t0 + dt, ops, params, opts);
    dq = state1.q_cur - exact1.q;
    dv = state1.v_cur - exact1.v;
    vtilde_exact = exact_first_order_vtilde(exact0, exact1, dt, ops, params);
    dvtilde = state1.v_tilde_new - vtilde_exact;
    dp = state1.p_cur - exact1.p;
    dp = dp - mean(dp(:));
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    gradp_err = zeros(ops.Ny, ops.Nx, 3);
    gradp_err(:, :, 1) = dpx;
    gradp_err(:, :, 2) = dpy;
    div_v = BE2_periodic_divergence(state1.v_cur, ops);

    err = struct();
    err.q_l2 = rms_norm(dq);
    err.v_l2 = rms_norm(dv);
    err.vtilde_l2 = rms_norm(dvtilde);
    err.combined_qv_l2 = sqrt(err.q_l2.^2 + err.v_l2.^2);
    err.p_zero_mean_l2 = rms_norm(dp);
    err.gradp_l2 = rms_norm(gradp_err);
    err.div_v_l2 = rms_norm(div_v);
    err.q_margin = BE2_q_margin_diagnostics(state1.q_cur, opts);
end

function vtilde = exact_first_order_vtilde(exact0, exact1, dt, ops, params)
    dp = exact1.p - exact0.p;
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    vtilde = exact1.v;
    vtilde(:, :, 1) = vtilde(:, :, 1) + dt / params.rho_s .* dpx;
    vtilde(:, :, 2) = vtilde(:, :, 2) + dt / params.rho_s .* dpy;
end

function errors = set_error_series(errors, err, idx)
    fields = fieldnames(errors);
    for k = 1:numel(fields)
        name = fields{k};
        if isfield(err, name) && isnumeric(err.(name))
            errors.(name)(idx) = err.(name);
        end
    end
end

function conclusion = choose_conclusion(audit, cfg)
    q_order = last_finite(audit.q_l2_orders);
    v_order = last_finite(audit.v_l2_orders);
    qv_order = last_finite(audit.combined_qv_l2_orders);
    max_qv_err = max([audit.q_l2_errors(:); audit.v_l2_errors(:)]);
    if ~all(audit.solver_success)
        conclusion = 'solver_tolerance_limited';
    elseif isfinite(max_qv_err) && max_qv_err < cfg.roundoff_floor
        conclusion = 'non_informative_roundoff';
    elseif all(isfinite([q_order, v_order, qv_order])) && ...
            min([q_order, v_order, qv_order]) > 1.7
        conclusion = 'full_parameter_startup_L2_second_order';
    elseif all(isfinite([q_order, v_order, qv_order])) && ...
            max([q_order, v_order, qv_order]) < 1.5
        conclusion = 'full_parameter_startup_L2_below_second_order';
    else
        conclusion = 'unresolved';
    end
end

function text = make_notes(audit)
    switch audit.conclusion
        case 'full_parameter_startup_L2_second_order'
            text = 'q/v/combined L2 one-step startup errors are consistent with second order';
        case 'full_parameter_startup_L2_below_second_order'
            text = 'q/v/combined L2 one-step startup errors are below second order';
        case 'solver_tolerance_limited'
            text = 'startup solve did not succeed for every dt; inspect startup_infos';
        otherwise
            text = ['full-parameter startup L2 audit completed; conclusion = ', ...
                audit.conclusion];
    end
end

function tf = startup_success_flag(info)
    tf = true;
    if isfield(info, 'success') && ~isempty(info.success)
        tf = tf && logical(info.success);
    elseif isfield(info, 'converged') && ~isempty(info.converged)
        tf = tf && logical(info.converged);
    end
    if isfield(info, 'q_admissible') && ~isempty(info.q_admissible)
        tf = tf && logical(info.q_admissible);
    end
    if isfield(info, 'final_residual_norm') && ~isempty(info.final_residual_norm)
        tf = tf && isfinite(info.final_residual_norm);
    end
end

function value = get_order_field(orders, name)
    value = NaN;
    if isstruct(orders) && isfield(orders, name)
        value = orders.(name);
    end
end

function value = numeric_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && isnumeric(s.(name)) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = last_finite(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function out = override_options(out, user_opts)
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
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
