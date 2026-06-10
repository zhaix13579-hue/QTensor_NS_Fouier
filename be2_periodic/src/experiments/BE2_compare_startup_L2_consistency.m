function cmp = BE2_compare_startup_L2_consistency(opts)
%BE2_COMPARE_STARTUP_L2_CONSISTENCY Compare startup one-step L2 consistency.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = compare_config(opts);
    policies = {'legacy_smoke_startup', 'fft_first_order_startup', ...
        'full_parameter_first_order_startup'};
    npol = numel(policies);
    norders = max(0, numel(cfg.dt_list) - 1);

    q_orders = NaN(npol, norders);
    v_orders = NaN(npol, norders);
    vtilde_orders = NaN(npol, norders);
    combined_qv_orders = NaN(npol, norders);
    pressure_diagnostics = cell(1, npol);
    reports = cell(1, npol);

    for p = 1:npol
        run_opts = cfg.opts;
        run_opts.startup_policy = policies{p};
        run_opts.startup_audit_Nx = cfg.Nx;
        run_opts.startup_audit_Ny = cfg.Ny;
        run_opts.startup_audit_dt_list = cfg.dt_list;
        run_opts.startup_parameter_regime = 'current';
        run_opts.be2_parameter_regime = 'current';
        if strcmp(policies{p}, 'full_parameter_first_order_startup')
            run_opts.full_parameter_startup_Nx = cfg.Nx;
            run_opts.full_parameter_startup_Ny = cfg.Ny;
            run_opts.full_parameter_startup_dt_list = cfg.dt_list;
            reports{p} = BE2_full_parameter_startup_one_step_L2_audit(run_opts);
            q_orders(p, :) = pad_to(reports{p}.q_l2_orders, norders);
            v_orders(p, :) = pad_to(reports{p}.v_l2_orders, norders);
            vtilde_orders(p, :) = pad_to(reports{p}.vtilde_l2_orders, norders);
            combined_qv_orders(p, :) = pad_to(reports{p}.combined_qv_l2_orders, norders);
            pressure_diagnostics{p} = reports{p}.pressure_diagnostic_orders;
        else
            reports{p} = BE2_startup_one_step_error_audit(run_opts);
            q_orders(p, :) = pad_to(reports{p}.q_orders, norders);
            v_orders(p, :) = pad_to(reports{p}.v_orders, norders);
            vtilde_orders(p, :) = pad_to(reports{p}.vtilde_orders, norders);
            combined_qv_orders(p, :) = pad_to(reports{p}.orders.combined_qv_l2, norders);
            pressure_diagnostics{p} = struct('p_zero_mean_l2', ...
                reports{p}.p_orders, 'gradp_l2', reports{p}.gradp_orders);
        end
    end

    cmp = struct();
    cmp.experiment_name = 'compare_startup_L2_consistency';
    cmp.experiment_only = true;
    cmp.Nx = cfg.Nx;
    cmp.Ny = cfg.Ny;
    cmp.dt_list = cfg.dt_list;
    cmp.policies = policies;
    cmp.q_l2_orders = q_orders;
    cmp.v_l2_orders = v_orders;
    cmp.vtilde_l2_orders = vtilde_orders;
    cmp.combined_qv_l2_orders = combined_qv_orders;
    cmp.pressure_diagnostics = pressure_diagnostics;
    cmp.reports = reports;
    cmp.conclusion = choose_conclusion(cmp);
    cmp.notes = make_notes(cmp);
end

function cfg = compare_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'startup_L2_compare_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'startup_L2_compare_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.dt_list = get_option(user_opts, 'startup_L2_compare_dt_list', ...
        get_option(user_opts, 'dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    cfg.dt_list = cfg.dt_list(:).';
    cfg.opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3, ...
        'gmres_tol', 1.0e-10, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-12, ...
        'q_boundary_warning_margin', 1.0e-3));
    cfg.opts = override_options(cfg.opts, user_opts);
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_compare_startup_L2_consistency:GridTooLarge', ...
            'startup L2 comparison is limited to Nx,Ny <= 8.');
    end
end

function conclusion = choose_conclusion(cmp)
    full_idx = find(strcmp(cmp.policies, 'full_parameter_first_order_startup'), 1);
    other_idx = setdiff(1:numel(cmp.policies), full_idx);
    full_order = last_finite(cmp.combined_qv_l2_orders(full_idx, :));
    other_orders = NaN(size(other_idx));
    for k = 1:numel(other_idx)
        other_orders(k) = last_finite(cmp.combined_qv_l2_orders(other_idx(k), :));
    end
    if isfinite(full_order) && full_order > 1.7 && ...
            any(isfinite(other_orders) & other_orders < 1.5)
        conclusion = 'full_parameter_startup_improves_L2_consistency';
    elseif isfinite(full_order) && full_order < 1.5 && ...
            all(isfinite(other_orders) & other_orders < 1.5)
        conclusion = 'all_startups_first_order';
    elseif isfinite(full_order) && all(isfinite(other_orders)) && ...
            max(abs(full_order - other_orders)) < 0.3
        conclusion = 'startup_difference_not_dominant';
    else
        conclusion = 'unresolved';
    end
end

function text = make_notes(cmp)
    if strcmp(cmp.conclusion, 'full_parameter_startup_improves_L2_consistency')
        text = 'full-parameter startup improves one-step q/v L2 consistency over legacy/FFT diagnostics';
    elseif strcmp(cmp.conclusion, 'all_startups_first_order')
        text = 'all tested startup policies remain first order in one-step q/v L2 consistency';
    else
        text = ['startup L2 comparison completed; conclusion = ', cmp.conclusion];
    end
end

function y = pad_to(x, n)
    y = NaN(1, n);
    x = x(:).';
    m = min(n, numel(x));
    if m > 0
        y(1:m) = x(1:m);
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
