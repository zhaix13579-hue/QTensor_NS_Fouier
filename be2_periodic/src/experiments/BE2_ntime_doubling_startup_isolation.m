function iso = BE2_ntime_doubling_startup_isolation(opts)
%BE2_NTIME_DOUBLING_STARTUP_ISOLATION Compare startup effects in Cauchy tests.
%   The exact-history case is a controlled full continuous-forced
%   manufactured experiment.  FFT and legacy startup cases are unforced smoke
%   self-convergence runs.  The comparison is diagnostic evidence only.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = isolation_config(opts);
    policies = {'exact_history', 'fft_first_order_startup'};
    if cfg.include_legacy
        policies{end + 1} = 'legacy_smoke_startup';
    end
    npol = numel(policies);
    norder = max(0, numel(cfg.ntime_list) - 2);

    q_orders = NaN(npol, norder);
    v_orders = NaN(npol, norder);
    vtilde_orders = NaN(npol, norder);
    combined_qv_orders = NaN(npol, norder);
    reports = cell(1, npol);
    report_errors = cell(1, npol);

    exact_opts = cfg.opts;
    exact_opts.exact_history_Nx = cfg.Nx;
    exact_opts.exact_history_Ny = cfg.Ny;
    exact_opts.exact_history_T = cfg.T;
    exact_opts.exact_history_ntime_list = cfg.ntime_list;
    reports{1} = BE2_exact_history_self_convergence_experiment(exact_opts);
    q_orders(1, :) = pad_to(reports{1}.orders.q_l2, norder);
    v_orders(1, :) = pad_to(reports{1}.orders.v_l2, norder);
    vtilde_orders(1, :) = pad_to(reports{1}.orders.vtilde_l2, norder);
    combined_qv_orders(1, :) = pad_to(reports{1}.orders.combined_qv_l2, norder);

    for p = 2:npol
        self_opts = cfg.opts;
        self_opts.ntime_Nx = cfg.Nx;
        self_opts.ntime_Ny = cfg.Ny;
        self_opts.ntime_T = cfg.T;
        self_opts.ntime_list = cfg.ntime_list;
        self_opts.ntime_max_steps = max(cfg.ntime_list);
        self_opts.startup_policy = policies{p};
        self_opts.be2_parameter_regime = cfg.parameter_regime;
        self_opts.startup_parameter_regime = cfg.parameter_regime;
        self_opts.run_spatial_check = false;
        try
            reports{p} = BE2_ntime_doubling_self_convergence_experiment(self_opts);
            q_orders(p, :) = pad_to(reports{p}.orders.q_l2, norder);
            v_orders(p, :) = pad_to(reports{p}.orders.v_l2, norder);
            vtilde_orders(p, :) = pad_to(reports{p}.orders.vtilde_l2, norder);
            combined_qv_orders(p, :) = pad_to(reports{p}.orders.combined_qv_l2, norder);
        catch err
            report_errors{p} = err.message;
            reports{p} = failed_report(policies{p}, err);
        end
    end

    startup_opts = cfg.opts;
    startup_opts.startup_audit_Nx = cfg.Nx;
    startup_opts.startup_audit_Ny = cfg.Ny;
    startup_opts.startup_parameter_regime = cfg.parameter_regime;
    startup_opts.be2_parameter_regime = cfg.parameter_regime;
    startup_error_audit = BE2_startup_one_step_error_audit(startup_opts);

    iso = struct();
    iso.experiment_name = 'ntime_doubling_startup_isolation';
    iso.experiment_only = true;
    iso.Nx = cfg.Nx;
    iso.Ny = cfg.Ny;
    iso.T = cfg.T;
    iso.ntime_list = cfg.ntime_list;
    iso.parameter_regime = cfg.parameter_regime;
    iso.policies = policies;
    iso.q_orders = q_orders;
    iso.v_orders = v_orders;
    iso.vtilde_orders = vtilde_orders;
    iso.combined_qv_orders = combined_qv_orders;
    iso.startup_error_orders = struct('q_l2', startup_error_audit.q_orders, ...
        'v_l2', startup_error_audit.v_orders, ...
        'vtilde_l2', startup_error_audit.vtilde_orders, ...
        'combined_qv_l2', startup_error_audit.orders.combined_qv_l2);
    iso.startup_error_audit = startup_error_audit;
    iso.reports = reports;
    iso.report_errors = report_errors;
    iso.equation_scope_note = ['exact_history uses full continuous-forced ', ...
        'manufactured equations; FFT and legacy policies use unforced smoke self-convergence'];
    iso.conclusion = choose_conclusion(iso);
    iso.notes = make_notes(iso);
end

function cfg = isolation_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'isolation_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'isolation_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.T = get_option(user_opts, 'isolation_T', get_option(user_opts, 'T', 2.0e-3));
    cfg.ntime_list = get_option(user_opts, 'isolation_ntime_list', ...
        get_option(user_opts, 'ntime_list', [2, 4, 8, 16]));
    cfg.ntime_list = cfg.ntime_list(:).';
    cfg.parameter_regime = char(get_option(user_opts, 'startup_parameter_regime', ...
        get_option(user_opts, 'be2_parameter_regime', 'current')));
    cfg.include_legacy = get_option(user_opts, 'isolation_include_legacy', true);
    cfg.opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3, ...
        'gmres_tol', 1.0e-9, 'gmres_maxit', 40, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-11, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'run_spatial_check', false));
    cfg.opts = override_options(cfg.opts, user_opts);
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_ntime_doubling_startup_isolation:GridTooLarge', ...
            'startup isolation smoke is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.ntime_list) < 3 || max(cfg.ntime_list) > 32
        error('BE2_ntime_doubling_startup_isolation:BadNtimeList', ...
            'ntime_list must contain at least three entries and at most 32 steps.');
    end
end

function conclusion = choose_conclusion(iso)
    exact_idx = find(strcmp(iso.policies, 'exact_history'), 1);
    fft_idx = find(strcmp(iso.policies, 'fft_first_order_startup'), 1);
    exact_order = last_finite(iso.combined_qv_orders(exact_idx, :));
    fft_order = last_finite(iso.combined_qv_orders(fft_idx, :));
    startup_order = min([last_finite(iso.startup_error_orders.q_l2), ...
        last_finite(iso.startup_error_orders.v_l2)]);
    if isfinite(exact_order) && exact_order > 1.7 && ...
            isfinite(fft_order) && fft_order < 1.5
        conclusion = 'exact_history_recovers_second_order_but_fft_startup_first_order';
    elseif isfinite(startup_order) && startup_order < 1.5 && ...
            isfinite(fft_order) && fft_order < 1.5
        conclusion = 'startup_error_dominates_unforced_self_convergence';
    elseif isfinite(exact_order) && isfinite(fft_order) && ...
            abs(exact_order - fft_order) < 0.3
        conclusion = 'startup_not_dominant';
    else
        conclusion = 'unresolved';
    end
end

function text = make_notes(iso)
    if strcmp(iso.conclusion, 'exact_history_recovers_second_order_but_fft_startup_first_order')
        text = ['controlled exact-history Cauchy recovers second order while ', ...
            'unforced FFT-startup self-convergence remains first order'];
    elseif strcmp(iso.conclusion, 'startup_error_dominates_unforced_self_convergence')
        text = ['startup one-step and unforced self-convergence both show ', ...
            'first-order trends in this diagnostic'];
    else
        text = ['startup isolation completed; conclusion = ', iso.conclusion];
    end
end

function report = failed_report(policy, err)
    report = struct();
    report.experiment_name = 'failed_startup_isolation_subcase';
    report.startup_policy = policy;
    report.success = false;
    report.error_identifier = err.identifier;
    report.error_message = err.message;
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
