function report = BE2_exact_state_truncation_residual_scaling(opts)
%BE2_EXACT_STATE_TRUNCATION_RESIDUAL_SCALING Full BE2 exact-state audit.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = audit_config(opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, 2*pi, 2*pi);
    n = numel(cfg.dt_list);

    RQ_norm = NaN(1, n);
    Rv_norm = NaN(1, n);
    R_norm = NaN(1, n);
    RQ_over_dt = NaN(1, n);
    Rv_over_dt = NaN(1, n);
    R_over_dt = NaN(1, n);
    projection_count = NaN(1, n);
    forcing_projection_count = NaN(1, n);
    q_lower = NaN(1, n);
    q_upper = NaN(1, n);
    div_exact = NaN(1, n);
    div_projected = NaN(1, n);
    rows = cell(n, 1);
    term_diagnostics = cell(n, 1);

    for k = 1:n
        dt = cfg.dt_list(k);
        params = make_params(dt);
        row = evaluate_one(cfg.tn, dt, ops, params, cfg.opts);
        rows{k} = row;
        term_diagnostics{k} = row.term_diagnostics;
        RQ_norm(k) = row.RQ_norm;
        Rv_norm(k) = row.Rv_norm;
        R_norm(k) = row.R_norm;
        RQ_over_dt(k) = row.RQ_norm / dt;
        Rv_over_dt(k) = row.Rv_norm / dt;
        R_over_dt(k) = row.R_norm / dt;
        projection_count(k) = row.projection_count;
        forcing_projection_count(k) = row.forcing_projection_count;
        q_lower(k) = row.q_margin.min_distance_to_lower;
        q_upper(k) = row.q_margin.min_distance_to_upper;
        div_exact(k) = row.div_v_exact_l2;
        div_projected(k) = row.div_vprojected_l2;
    end

    residuals = struct('RQ_norm', RQ_norm, 'Rv_norm', Rv_norm, 'R_norm', R_norm);
    residuals_over_dt = struct('RQ_norm_over_dt', RQ_over_dt, ...
        'Rv_norm_over_dt', Rv_over_dt, 'R_norm_over_dt', R_over_dt);
    orders = BE2_estimate_temporal_order(residuals, cfg.dt_list);
    orders_over_dt = BE2_estimate_temporal_order(residuals_over_dt, cfg.dt_list);

    report = struct();
    report.experiment_name = 'full_be2_exact_state_truncation_residual_scaling';
    report.model = 'full_be2_continuous_forced';
    report.Nx = cfg.Nx;
    report.Ny = cfg.Ny;
    report.tn = cfg.tn;
    report.dt_list = cfg.dt_list;
    report.residuals = residuals;
    report.residuals_over_dt = residuals_over_dt;
    report.orders = orders;
    report.orders_over_dt = orders_over_dt;
    report.rows = rows;
    report.term_diagnostics = term_diagnostics;
    report.projection_count = projection_count;
    report.forcing_projection_count = forcing_projection_count;
    report.q_margin_summary = struct('min_distance_to_lower', min(q_lower), ...
        'min_distance_to_upper', min(q_upper), ...
        'per_dt_distance_to_lower', q_lower, ...
        'per_dt_distance_to_upper', q_upper);
    report.divergence_summary = struct('max_div_v_exact_l2', max(div_exact), ...
        'max_div_vprojected_l2', max(div_projected), ...
        'per_dt_div_v_exact_l2', div_exact, ...
        'per_dt_div_vprojected_l2', div_projected);
    report.scaling_conclusion = scaling_conclusion(orders);
    report.notes = make_notes(report);
end

function row = evaluate_one(tn, dt, ops, params, opts)
    ex_prev = BE2_manufactured_qv_solution(tn - dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(tn, ops, params, opts);
    ex_new = BE2_manufactured_qv_solution(tn + dt, ops, params, opts);
    dp = ex_new.p - ex_cur.p;
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    v_tilde_new = ex_new.v;
    v_tilde_new(:, :, 1) = v_tilde_new(:, :, 1) + dt / (2 * params.rho_s) * dpx;
    v_tilde_new(:, :, 2) = v_tilde_new(:, :, 2) + dt / (2 * params.rho_s) * dpy;
    U_exact = BE2_pack_unknown_qv(ex_new.q, v_tilde_new);
    forcing_mid = BE2_continuous_forcing_full_be2_terms(tn + 0.5 * dt, ...
        ops, params, opts);
    ctx = BE2_make_Q_residual_context_periodic(ex_cur.q, ex_prev.q, ...
        ex_cur.v, ex_prev.v, ops, params, opts);

    [RQ, termsQ] = BE2_residual_Q_full_continuous_forced_experiment( ...
        ex_new.q, v_tilde_new, ex_cur.q, ctx, forcing_mid, ops, params, opts);
    [Rv, termsV] = BE2_residual_momentum_full_continuous_forced_experiment( ...
        v_tilde_new, ex_new.q, ex_cur.p, ex_cur.v, ex_cur.q, ctx, ...
        forcing_mid, ops, params, opts);
    [R, termsC] = BE2_residual_coupled_full_continuous_forced_experiment( ...
        U_exact, ex_cur.q, ex_prev.q, ex_cur.v, ex_prev.v, ex_cur.p, ...
        forcing_mid, ops, params, opts);

    [v_projected, p_projected, proj_info] = BE2_project_velocity_second_order( ...
        v_tilde_new, ex_cur.p, ops, params);
    div_projected = BE2_periodic_divergence(v_projected, ops);

    row = struct();
    row.dt = dt;
    row.tn = tn;
    row.RQ_norm = norm(RQ(:), 2);
    row.Rv_norm = norm(Rv(:), 2);
    row.R_norm = norm(R(:), 2);
    row.RQ_norm_over_dt = row.RQ_norm / dt;
    row.Rv_norm_over_dt = row.Rv_norm / dt;
    row.R_norm_over_dt = row.R_norm / dt;
    row.termsQ = termsQ;
    row.termsV = termsV;
    row.termsC = termsC;
    row.term_diagnostics = forcing_mid.term_diagnostics;
    row.projection_count = ctx.proj_info.projection_count;
    row.forcing_projection_count = forcing_mid.projection_count;
    row.max_projection_correction = ctx.proj_info.max_correction_inf;
    row.q_margin = ex_new.q_margin;
    row.div_v_exact_l2 = ex_new.div_v_l2;
    row.div_vprojected_l2 = sqrt(mean(div_projected(:).^2));
    row.proj_info = proj_info;
    row.pressure_mean_projected = mean(p_projected(:));
    row.v_projection_error_l2 = sqrt(mean((v_projected(:) - ex_new.v(:)).^2));
end

function cfg = audit_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'full_be2_truncation_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'full_be2_truncation_Ny', get_option(user_opts, 'Ny', 4));
    cfg.tn = get_option(user_opts, 'full_be2_truncation_tn', 0.1);
    cfg.dt_list = get_option(user_opts, 'full_be2_truncation_dt_list', ...
        [1.0e-3, 5.0e-4, 2.5e-4, 1.25e-4]);
    cfg.dt_list = cfg.dt_list(:).';
    cfg.opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3, ...
        'q_boundary_warning_margin', 1.0e-3));
    cfg.opts = override_options(cfg.opts, user_opts);
    validate_config(cfg);
end

function params = make_params(dt)
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
end

function out = override_options(out, user_opts)
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
end

function validate_config(cfg)
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_exact_state_truncation_residual_scaling:GridTooLarge', ...
            'full BE2 truncation audit is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.dt_list) < 3 || any(cfg.dt_list <= 0)
        error('BE2_exact_state_truncation_residual_scaling:BadDtList', ...
            'dt_list must contain at least three positive values.');
    end
end

function text = scaling_conclusion(orders)
    vals = [last_order(orders, 'RQ_norm'), last_order(orders, 'Rv_norm'), ...
        last_order(orders, 'R_norm')];
    if all(isfinite(vals)) && min(vals) > 2.5
        text = 'residual_scaling_consistent_with_third_order_local_residual_smoke';
    elseif all(isfinite(vals)) && min(vals) > 1.5
        text = 'residual_scaling_partial_or_mixed';
    else
        text = 'residual_scaling_poor_or_unresolved';
    end
end

function text = make_notes(report)
    if any(report.projection_count ~= 0) || any(report.forcing_projection_count ~= 0)
        text = 'qbar projection occurred; smooth interior truncation audit is contaminated';
    else
        text = ['full BE2 exact-state continuous forcing residual scaling audit; ', ...
            'no forced full BE2 solve was run'];
    end
end

function value = last_order(orders, name)
    value = NaN;
    if isstruct(orders) && isfield(orders, name)
        x = orders.(name);
        idx = find(isfinite(x), 1, 'last');
        if ~isempty(idx)
            value = x(idx);
        end
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

