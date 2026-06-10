function audit = BE2_startup_one_step_error_audit(opts)
%BE2_STARTUP_ONE_STEP_ERROR_AUDIT Diagnose startup one-step errors.
%   Experiment-only audit for Round 32.  It compares the startup-only
%   first-order step against the smooth manufactured fields.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = audit_config(opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, cfg.Lx, cfg.Ly);
    n = numel(cfg.dt_list);

    errors = init_error_series(n);
    startup_residuals = NaN(1, n);
    startup_initial_residuals = NaN(1, n);
    q_margin_lower = NaN(1, n);
    div_after = NaN(1, n);
    qbar_projection_count = NaN(1, n);
    startup_success = false(1, n);
    parameter_warning = false(1, n);
    startup_infos = cell(1, n);
    parameter_audits = cell(1, n);

    for k = 1:n
        dt = cfg.dt_list(k);
        params = make_params(dt, cfg.parameter_regime);
        step_opts = cfg.opts;
        step_opts.be2_parameter_regime = cfg.parameter_regime;
        step_opts.startup_parameter_regime = cfg.parameter_regime;
        exact0 = BE2_manufactured_qv_solution(cfg.t0, ops, params, step_opts);
        state0 = struct('q_cur', exact0.q, 'v_cur', exact0.v, ...
            'p_cur', exact0.p, 't_cur', cfg.t0, 'step', 0);

        step_opts.startup_policy = cfg.startup_policy;
        [state1, info] = BE2_apply_startup_policy(state0, ops, params, step_opts);
        info.success = startup_success_flag(info);
        parameter_audits{k} = get_parameter_audit(info, params, step_opts);
        info.parameter_compatibility_audit = parameter_audits{k};
        info.parameter_warning = parameter_audits{k}.warning;
        startup_infos{k} = info;

        err = BE2_full_continuous_forced_error_norms(state1, cfg.t0 + dt, ...
            ops, params, step_opts);
        errors = set_error_series(errors, err, k);
        startup_initial_residuals(k) = numeric_field(info, 'initial_residual_norm', NaN);
        startup_residuals(k) = numeric_field(info, 'final_residual_norm', NaN);
        q_margin_lower(k) = err.q_margin.min_distance_to_lower;
        div_after(k) = rms_norm(BE2_periodic_divergence(state1.v_cur, ops));
        qbar_projection_count(k) = numeric_field(info, 'closure_old_projection_count', NaN);
        startup_success(k) = info.success;
        parameter_warning(k) = ~isempty(parameter_audits{k}.warning);
    end

    orders = BE2_estimate_temporal_order(errors, cfg.dt_list);

    audit = struct();
    audit.experiment_name = 'startup_one_step_error_audit';
    audit.experiment_only = true;
    audit.Nx = cfg.Nx;
    audit.Ny = cfg.Ny;
    audit.t0 = cfg.t0;
    audit.dt_list = cfg.dt_list;
    audit.parameter_regime = cfg.parameter_regime;
    audit.startup_policy = cfg.startup_policy;
    audit.errors = errors;
    audit.q_errors = errors.q_l2;
    audit.v_errors = errors.v_l2;
    audit.vtilde_errors_if_available = errors.vtilde_l2;
    audit.p_zero_mean_errors = errors.p_zero_mean_l2;
    audit.gradp_errors = errors.gradp_l2;
    audit.orders = orders;
    audit.q_orders = order_field(orders, 'q_l2');
    audit.v_orders = order_field(orders, 'v_l2');
    audit.vtilde_orders = order_field(orders, 'vtilde_l2');
    audit.p_orders = order_field(orders, 'p_zero_mean_l2');
    audit.gradp_orders = order_field(orders, 'gradp_l2');
    audit.startup_initial_residuals = startup_initial_residuals;
    audit.startup_residuals = startup_residuals;
    audit.startup_success = startup_success;
    audit.q_margin = struct('min_distance_to_lower', min(q_margin_lower), ...
        'per_dt_distance_to_lower', q_margin_lower);
    audit.div_after_projection = div_after;
    audit.max_div_after_projection = max(div_after);
    audit.qbar_projection_count = qbar_projection_count;
    audit.parameter_warning_present = any(parameter_warning);
    audit.parameter_warning_by_dt = parameter_warning;
    audit.parameter_audits = parameter_audits;
    audit.startup_infos = startup_infos;
    audit.conclusion = choose_conclusion(audit);
    audit.notes = make_notes(audit);
end

function cfg = audit_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'startup_audit_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'startup_audit_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.Lx = get_option(user_opts, 'Lx', 2*pi);
    cfg.Ly = get_option(user_opts, 'Ly', 2*pi);
    cfg.t0 = get_option(user_opts, 'startup_audit_t0', get_option(user_opts, 't0', 0.0));
    cfg.dt_list = get_option(user_opts, 'startup_audit_dt_list', ...
        get_option(user_opts, 'dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    cfg.dt_list = cfg.dt_list(:).';
    cfg.parameter_regime = char(get_option(user_opts, 'startup_parameter_regime', ...
        get_option(user_opts, 'be2_parameter_regime', 'current')));
    cfg.startup_policy = char(get_option(user_opts, 'startup_policy', 'fft_first_order_startup'));
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3, ...
        'gmres_tol', 1.0e-8, 'gmres_maxit', 40, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'startup_policy', 'fft_first_order_startup'));
    cfg.opts = override_options(cfg.opts, user_opts);
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_startup_one_step_error_audit:GridTooLarge', ...
            'startup audit is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.dt_list) < 3 || any(cfg.dt_list <= 0)
        error('BE2_startup_one_step_error_audit:BadDtList', ...
            'dt_list must contain at least three positive entries.');
    end
end

function audit = get_parameter_audit(info, params, opts)
    if isstruct(info) && isfield(info, 'parameter_compatibility_audit') && ...
            isstruct(info.parameter_compatibility_audit)
        audit = info.parameter_compatibility_audit;
    elseif isfield(opts, 'startup_policy') && ...
            strcmp(char(opts.startup_policy), 'full_parameter_first_order_startup')
        audit = struct('source', 'full_parameter_first_order_startup_parameter_audit', ...
            'values', struct('c', params.c, 'zeta', params.zeta, ...
            'I22', params.I22, 'm0', params.m0), ...
            'is_reference_compatible', true, 'warning', '', ...
            'warning_fields', {{}});
    else
        audit = BE2_startup_parameter_compatibility_audit(params, opts);
    end
end

function params = make_params(dt, regime)
    switch char(regime)
        case {'current', 'current_be2_smoke', 'full_be2_smoke'}
            base = struct('dt', dt, 'rho_s', 1.1, ...
                'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
                'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05);
        case {'normalized', 'reference_compatible', 'fft_normalized'}
            base = struct('dt', dt, 'rho_s', 1.1, ...
                'eta', 0.6, 'c', 1.0, 'zeta', 1.0, 'I22', 1.0, 'm0', 1.0, ...
                'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05);
        otherwise
            error('BE2_startup_one_step_error_audit:BadParameterRegime', ...
                'unknown parameter regime "%s".', char(regime));
    end
    params = BE2_default_params(base);
end

function errors = init_error_series(n)
    fields = {'q_l2', 'v_l2', 'vtilde_l2', 'p_zero_mean_l2', 'gradp_l2', ...
        'combined_qv_l2', 'div_v_l2'};
    errors = struct();
    for k = 1:numel(fields)
        errors.(fields{k}) = NaN(1, n);
    end
end

function errors = set_error_series(errors, err, idx)
    fields = fieldnames(errors);
    for k = 1:numel(fields)
        name = fields{k};
        if isfield(err, name) && isnumeric(err.(name)) && ~isempty(err.(name))
            errors.(name)(idx) = err.(name);
        end
    end
end

function conclusion = choose_conclusion(audit)
    if audit.parameter_warning_present
        conclusion = 'startup_parameter_mismatch_suspected';
        return;
    end
    q_order = last_finite(audit.q_orders);
    v_order = last_finite(audit.v_orders);
    max_err = max([audit.q_errors(:); audit.v_errors(:)]);
    if isfinite(max_err) && max_err < 1.0e-12
        conclusion = 'non_informative_roundoff';
    elseif all(isfinite([q_order, v_order])) && min([q_order, v_order]) > 1.7
        conclusion = 'startup_one_step_second_order';
    elseif all(isfinite([q_order, v_order])) && max([q_order, v_order]) < 1.5
        conclusion = 'startup_one_step_first_order';
    elseif any(~audit.startup_success)
        conclusion = 'startup_exact_comparison_not_applicable';
    else
        conclusion = 'unresolved';
    end
end

function text = make_notes(audit)
    if strcmp(audit.conclusion, 'startup_parameter_mismatch_suspected')
        text = ['FFT startup parameter audit warns that c/zeta/I22/m0 are not ', ...
            'normalized-reference compatible; one-step manufactured errors are diagnostic only'];
    elseif strcmp(audit.conclusion, 'startup_one_step_second_order')
        text = 'FFT startup one-step comparison is consistent with a second-order startup error trend in this small audit';
    elseif strcmp(audit.conclusion, 'startup_one_step_first_order')
        text = 'FFT startup one-step comparison shows a first-order trend in this small audit';
    else
        text = ['startup one-step manufactured comparison completed; conclusion = ', ...
            audit.conclusion];
    end
end

function tf = startup_success_flag(info)
    tf = true;
    if isfield(info, 'converged') && ~isempty(info.converged)
        tf = tf && logical(info.converged);
    end
    if isfield(info, 'q_admissible') && ~isempty(info.q_admissible)
        tf = tf && logical(info.q_admissible);
    end
    if isfield(info, 'final_residual_norm') && ~isempty(info.final_residual_norm)
        tf = tf && isfinite(info.final_residual_norm);
    end
end

function value = order_field(orders, name)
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
