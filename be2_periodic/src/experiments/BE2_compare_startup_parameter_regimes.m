function cmp = BE2_compare_startup_parameter_regimes(opts)
%BE2_COMPARE_STARTUP_PARAMETER_REGIMES Compare FFT startup parameter regimes.
%   Round 32 experiment-only diagnostic.  It does not parameterize the FFT
%   startup; it only records whether the normalized startup mismatch appears
%   in one-step and ntime-doubling diagnostics.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = compare_config(opts);
    regimes = {'normalized', 'current'};
    nreg = numel(regimes);
    nstartup_order = max(0, numel(cfg.startup_dt_list) - 1);
    nself_order = max(0, numel(cfg.ntime_list) - 2);

    parameter_warnings = false(1, nreg);
    startup_q_orders = NaN(nreg, nstartup_order);
    startup_v_orders = NaN(nreg, nstartup_order);
    self_q_orders = NaN(nreg, nself_order);
    self_v_orders = NaN(nreg, nself_order);
    self_vtilde_orders = NaN(nreg, nself_order);
    self_combined_orders = NaN(nreg, nself_order);
    startup_audits = cell(1, nreg);
    self_reports = cell(1, nreg);

    for r = 1:nreg
        regime = regimes{r};
        startup_opts = cfg.opts;
        startup_opts.startup_parameter_regime = regime;
        startup_opts.be2_parameter_regime = regime;
        startup_opts.startup_audit_Nx = cfg.Nx;
        startup_opts.startup_audit_Ny = cfg.Ny;
        startup_opts.startup_audit_dt_list = cfg.startup_dt_list;
        startup_opts.startup_audit_t0 = cfg.t0;
        startup_audits{r} = BE2_startup_one_step_error_audit(startup_opts);
        parameter_warnings(r) = startup_audits{r}.parameter_warning_present;
        startup_q_orders(r, :) = pad_to(startup_audits{r}.q_orders, nstartup_order);
        startup_v_orders(r, :) = pad_to(startup_audits{r}.v_orders, nstartup_order);

        self_opts = cfg.opts;
        self_opts.startup_parameter_regime = regime;
        self_opts.be2_parameter_regime = regime;
        self_opts.ntime_Nx = cfg.Nx;
        self_opts.ntime_Ny = cfg.Ny;
        self_opts.ntime_T = cfg.T;
        self_opts.ntime_list = cfg.ntime_list;
        self_opts.ntime_max_steps = max(cfg.ntime_list);
        self_opts.startup_policy = 'fft_first_order_startup';
        self_opts.run_spatial_check = false;
        self_reports{r} = BE2_ntime_doubling_self_convergence_experiment(self_opts);
        self_q_orders(r, :) = pad_to(self_reports{r}.orders.q_l2, nself_order);
        self_v_orders(r, :) = pad_to(self_reports{r}.orders.v_l2, nself_order);
        self_vtilde_orders(r, :) = pad_to(self_reports{r}.orders.vtilde_l2, nself_order);
        self_combined_orders(r, :) = pad_to(self_reports{r}.orders.combined_qv_l2, nself_order);
    end

    cmp = struct();
    cmp.experiment_name = 'compare_startup_parameter_regimes';
    cmp.experiment_only = true;
    cmp.Nx = cfg.Nx;
    cmp.Ny = cfg.Ny;
    cmp.T = cfg.T;
    cmp.t0 = cfg.t0;
    cmp.regimes = regimes;
    cmp.startup_dt_list = cfg.startup_dt_list;
    cmp.ntime_list = cfg.ntime_list;
    cmp.parameter_warnings = parameter_warnings;
    cmp.startup_q_orders = startup_q_orders;
    cmp.startup_v_orders = startup_v_orders;
    cmp.self_convergence_q_orders = self_q_orders;
    cmp.self_convergence_v_orders = self_v_orders;
    cmp.self_convergence_vtilde_orders = self_vtilde_orders;
    cmp.self_convergence_combined_qv_orders = self_combined_orders;
    cmp.startup_audits = startup_audits;
    cmp.self_convergence_reports = self_reports;
    cmp.conclusion = choose_conclusion(cmp);
    cmp.notes = make_notes(cmp);
end

function cfg = compare_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'parameter_compare_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'parameter_compare_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.T = get_option(user_opts, 'parameter_compare_T', get_option(user_opts, 'T', 4.0e-5));
    cfg.t0 = get_option(user_opts, 'parameter_compare_t0', get_option(user_opts, 't0', 0.0));
    cfg.startup_dt_list = get_option(user_opts, 'parameter_compare_startup_dt_list', ...
        get_option(user_opts, 'startup_audit_dt_list', [1.0e-3, 5.0e-4, 2.5e-4]));
    cfg.startup_dt_list = cfg.startup_dt_list(:).';
    cfg.ntime_list = get_option(user_opts, 'parameter_compare_ntime_list', ...
        get_option(user_opts, 'ntime_list', [2, 4, 8, 16]));
    cfg.ntime_list = cfg.ntime_list(:).';
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3, ...
        'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'startup_policy', 'fft_first_order_startup', ...
        'run_spatial_check', false));
    cfg.opts = override_options(cfg.opts, user_opts);
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_compare_startup_parameter_regimes:GridTooLarge', ...
            'parameter regime comparison is limited to Nx,Ny <= 8.');
    end
end

function conclusion = choose_conclusion(cmp)
    norm_idx = find(strcmp(cmp.regimes, 'normalized'), 1);
    cur_idx = find(strcmp(cmp.regimes, 'current'), 1);
    norm_order = last_finite(cmp.self_convergence_combined_qv_orders(norm_idx, :));
    cur_order = last_finite(cmp.self_convergence_combined_qv_orders(cur_idx, :));
    norm_start = min([last_finite(cmp.startup_q_orders(norm_idx, :)), ...
        last_finite(cmp.startup_v_orders(norm_idx, :))]);
    cur_start = min([last_finite(cmp.startup_q_orders(cur_idx, :)), ...
        last_finite(cmp.startup_v_orders(cur_idx, :))]);

    if cmp.parameter_warnings(cur_idx) && ~cmp.parameter_warnings(norm_idx) && ...
            isfinite(norm_order) && isfinite(cur_order) && norm_order > cur_order + 0.3
        conclusion = 'normalized_startup_improves_consistency';
    elseif cmp.parameter_warnings(cur_idx) && cur_order < 1.5 && ...
            (norm_order > 1.7 || norm_start > cur_start + 0.3)
        conclusion = 'parameter_mismatch_explains_first_order_trend';
    elseif isfinite(norm_order) && isfinite(cur_order) && norm_order < 1.5 && cur_order < 1.5
        conclusion = 'both_regimes_first_order';
    elseif cmp.parameter_warnings(cur_idx) && isfinite(norm_order) && isfinite(cur_order) && ...
            abs(norm_order - cur_order) < 0.3
        conclusion = 'parameter_mismatch_not_dominant';
    else
        conclusion = 'unresolved';
    end
end

function text = make_notes(cmp)
    if strcmp(cmp.conclusion, 'both_regimes_first_order')
        text = 'normalized and current-parameter smoke self-convergence both show first-order trends in this diagnostic';
    elseif strcmp(cmp.conclusion, 'parameter_mismatch_explains_first_order_trend')
        text = 'current-parameter warning plus improved normalized behavior points to FFT startup parameter mismatch';
    elseif strcmp(cmp.conclusion, 'parameter_mismatch_not_dominant')
        text = 'current parameters warn, but normalized behavior is not materially better in this smoke diagnostic';
    else
        text = ['startup parameter regime comparison completed; conclusion = ', ...
            cmp.conclusion];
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
