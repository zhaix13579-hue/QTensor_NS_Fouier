function report = BE2_exact_history_self_convergence_experiment(opts)
%BE2_EXACT_HISTORY_SELF_CONVERGENCE_EXPERIMENT Controlled Cauchy audit.
%   Uses the full continuous-forced manufactured solve with exact history so
%   the ntime-doubling adjacent-difference framework can be checked without
%   FFT startup transients.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = experiment_config(opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, 2*pi, 2*pi);
    n = numel(cfg.ntime_list);

    results = cell(1, n);
    run_infos = cell(1, n);
    solver_success = false(1, n);
    q_margin_min = NaN(1, n);
    div_after = NaN(1, n);
    qbar_projection_count = NaN(1, n);

    for k = 1:n
        dt = cfg.T / cfg.ntime_list(k);
        params = make_params(dt);
        state0 = BE2_make_full_forced_exact_history(cfg.t0, dt, ops, params, cfg.opts);
        [state_final, run_info] = BE2_run_short_full_continuous_forced_manufactured( ...
            state0, dt, cfg.T, ops, params, cfg.opts);

        result = struct();
        result.experiment_only = true;
        result.reference_case = 'full_continuous_forced_exact_history';
        result.ntime = cfg.ntime_list(k);
        result.dt = dt;
        result.T = cfg.T;
        result.Nx = cfg.Nx;
        result.Ny = cfg.Ny;
        result.ops = ops;
        result.state_final = state_final;
        result.vtilde_final = get_vtilde(state_final);
        result.run_info = run_info;
        results{k} = result;
        run_infos{k} = run_info;

        solver_success(k) = run_info.success;
        q_margin_min(k) = run_info.min_q_distance_to_lower;
        div_after(k) = run_info.max_div_after_projection;
        qbar_projection_count(k) = run_info.max_qbar_projection_count;
    end

    diffs = BE2_compute_adjacent_ntime_differences(results, cfg.opts);
    orders = BE2_estimate_orders_from_adjacent_differences(diffs, cfg.ntime_list, cfg.opts);

    report = struct();
    report.experiment_name = 'exact_history_self_convergence_experiment';
    report.experiment_only = true;
    report.model = 'full_continuous_forced_manufactured';
    report.startup_policy = 'exact_history';
    report.startup_mode = 'exact_history';
    report.reference_free = false;
    report.Nx = cfg.Nx;
    report.Ny = cfg.Ny;
    report.T = cfg.T;
    report.t0 = cfg.t0;
    report.ntime_list = cfg.ntime_list;
    report.dt_list = cfg.T ./ cfg.ntime_list;
    report.results = results;
    report.run_info = run_infos;
    report.diffs = diffs;
    report.orders = orders;
    report.solver_success = solver_success;
    report.q_margin_min = min(q_margin_min);
    report.q_margin_min_by_ntime = q_margin_min;
    report.max_div_after_projection = max(div_after);
    report.div_after_projection_by_ntime = div_after;
    report.max_qbar_projection_count = max(qbar_projection_count);
    report.qbar_projection_count_by_ntime = qbar_projection_count;
    report.conclusion = choose_conclusion(report);
    report.notes = make_notes(report);
end

function cfg = experiment_config(user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'exact_history_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'exact_history_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.T = get_option(user_opts, 'exact_history_T', get_option(user_opts, 'T', 2.0e-3));
    cfg.t0 = get_option(user_opts, 'exact_history_t0', get_option(user_opts, 't0', 0.0));
    cfg.ntime_list = get_option(user_opts, 'exact_history_ntime_list', ...
        get_option(user_opts, 'ntime_list', [2, 4, 8, 16]));
    cfg.ntime_list = cfg.ntime_list(:).';
    cfg.opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'manufactured_q_amplitude', 1.0e-3, ...
        'gmres_tol', 1.0e-11, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-13, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'full_continuous_forced_initial_guess_policy', 'exact_perturbed', ...
        'full_continuous_forced_initial_perturbation', 1.0e-7));
    cfg.opts = override_options(cfg.opts, user_opts);
    if cfg.Nx > 8 || cfg.Ny > 8
        error('BE2_exact_history_self_convergence_experiment:GridTooLarge', ...
            'exact-history self-convergence smoke is limited to Nx,Ny <= 8.');
    end
    if numel(cfg.ntime_list) < 3 || any(cfg.ntime_list <= 0) || ...
            any(cfg.ntime_list ~= round(cfg.ntime_list))
        error('BE2_exact_history_self_convergence_experiment:BadNtimeList', ...
            'ntime_list must contain at least three positive integers.');
    end
    for k = 1:numel(cfg.ntime_list)
        steps = cfg.ntime_list(k);
        if steps > 32
            error('BE2_exact_history_self_convergence_experiment:TooManySteps', ...
                'exact-history smoke is limited to at most 32 steps.');
        end
    end
end

function params = make_params(dt)
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
end

function vtilde = get_vtilde(state)
    if isfield(state, 'v_tilde_new') && ~isempty(state.v_tilde_new)
        vtilde = state.v_tilde_new;
    else
        vtilde = state.v_cur;
    end
end

function conclusion = choose_conclusion(report)
    if ~all(report.solver_success)
        conclusion = 'unresolved';
        return;
    end
    if report.max_qbar_projection_count ~= 0
        conclusion = 'unresolved';
        return;
    end
    q_order = last_finite(report.orders.q_l2);
    v_order = last_finite(report.orders.v_l2);
    qv_order = last_finite(report.orders.combined_qv_l2);
    max_diff = max([report.diffs.q_l2(:); report.diffs.v_l2(:); ...
        report.diffs.combined_qv_l2(:)]);
    if isfinite(max_diff) && max_diff < 1.0e-12
        conclusion = 'non_informative_roundoff';
    elseif all(isfinite([q_order, v_order, qv_order])) && ...
            min([q_order, v_order, qv_order]) > 1.7
        conclusion = 'ntime_doubling_framework_recovers_second_order_with_exact_history';
    elseif all(isfinite([q_order, v_order, qv_order]))
        conclusion = 'ntime_doubling_framework_problem_detected';
    else
        conclusion = 'unresolved';
    end
end

function text = make_notes(report)
    if strcmp(report.conclusion, 'ntime_doubling_framework_recovers_second_order_with_exact_history')
        text = ['exact-history full continuous-forced manufactured Cauchy ', ...
            'differences recover a near second-order trend'];
    elseif strcmp(report.conclusion, 'ntime_doubling_framework_problem_detected')
        text = ['exact-history full continuous-forced manufactured Cauchy ', ...
            'differences do not recover second order; inspect framework diagnostics'];
    else
        text = ['exact-history self-convergence audit completed; conclusion = ', ...
            report.conclusion];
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
