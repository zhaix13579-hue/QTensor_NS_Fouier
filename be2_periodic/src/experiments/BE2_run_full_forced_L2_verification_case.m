function run = BE2_run_full_forced_L2_verification_case(case_def, opts)
%BE2_RUN_FULL_FORCED_L2_VERIFICATION_CASE Run one L2 verification case.
%   Experiment-only helper for Round 34.  It supports exact-history body
%   checks and complete-scheme checks with full-parameter startup.
    if nargin < 1 || isempty(case_def)
        family = BE2_l2_verification_case_family(opts);
        case_def = family(1);
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    cfg = case_config(case_def, opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, cfg.Lx, cfg.Ly);
    params = l2_default_params(cfg.dt);
    case_opts = cfg.case_opts;
    params.dt = cfg.dt;

    switch cfg.startup_mode
        case 'matched_full_parameter_startup'
            [state_start, startup_info] = matched_startup_history( ...
                cfg.t0, cfg.dt, ops, params, case_opts);
            remaining_T = cfg.T - cfg.dt;
            if remaining_T > 0
                [final_state, run_info] = ...
                    BE2_run_short_full_continuous_forced_manufactured( ...
                    state_start, cfg.dt, remaining_T, ops, params, case_opts);
            else
                final_state = state_start;
                run_info = one_step_run_info(state_start, startup_info, cfg, ops, params, case_opts);
            end
        case 'exact_history'
            startup_info = struct('source', 'exact_history', ...
                'used_first_order_projection', false, 'used_analytic_jvp', false, ...
                'success', true);
            state_start = BE2_make_full_forced_exact_history(cfg.t0, cfg.dt, ...
                ops, params, case_opts);
            [final_state, run_info] = ...
                BE2_run_short_full_continuous_forced_manufactured( ...
                state_start, cfg.dt, cfg.T, ops, params, case_opts);
        otherwise
            error('BE2_run_full_forced_L2_verification_case:BadStartupMode', ...
                'unknown l2_startup_mode "%s".', cfg.startup_mode);
    end

    errors = BE2_full_continuous_forced_error_norms(final_state, cfg.t0 + cfg.T, ...
        ops, params, case_opts);
    div_final = BE2_periodic_divergence(final_state.v_cur, ops);
    q_margin = BE2_q_margin_diagnostics(final_state.q_cur, case_opts);

    run = struct();
    run.experiment_name = 'full_forced_L2_verification_case';
    run.experiment_only = true;
    run.case_name = case_def.name;
    run.case = case_def;
    run.Nx = cfg.Nx;
    run.Ny = cfg.Ny;
    run.T = cfg.T;
    run.t0 = cfg.t0;
    run.ntime = cfg.ntime;
    run.dt = cfg.dt;
    run.startup_mode = cfg.startup_mode;
    run.startup_policy = startup_policy_for_mode(cfg.startup_mode);
    run.startup_info = startup_info;
    run.state_start = state_start;
    run.final_state = final_state;
    run.run_info = run_info;
    run.errors = errors;
    run.q_l2 = errors.q_l2;
    run.v_l2 = errors.v_l2;
    run.vtilde_l2 = errors.vtilde_l2;
    run.combined_qv_l2 = errors.combined_qv_l2;
    run.p_zero_mean_l2 = errors.p_zero_mean_l2;
    run.gradp_l2 = errors.gradp_l2;
    run.q_admissible = q_margin.is_admissible;
    run.q_margin = q_margin;
    run.div_after_projection = sqrt(mean(div_final(:).^2));
    run.max_div_after_projection = max(numeric_field(run_info, ...
        'max_div_after_projection', run.div_after_projection), run.div_after_projection);
    run.max_qbar_projection_count = numeric_field(run_info, 'max_qbar_projection_count', 0);
    run.max_forcing_projection_count = numeric_field(run_info, 'max_forcing_projection_count', 0);
    run.max_residual_reduction_ratio = numeric_field(run_info, ...
        'max_residual_reduction_ratio', NaN);
    run.solver_success = logical(numeric_field(run_info, 'success', true)) && ...
        run.q_admissible && all(isfinite([run.q_l2, run.v_l2, run.vtilde_l2, ...
        run.combined_qv_l2, run.p_zero_mean_l2, run.gradp_l2]));
    run.pressure_diagnostic_only = true;
    run.no_production_claim = true;
end

function cfg = case_config(case_def, user_opts)
    cfg = struct();
    cfg.Nx = get_option(user_opts, 'l2_verification_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'l2_verification_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.Lx = get_option(user_opts, 'Lx', 2*pi);
    cfg.Ly = get_option(user_opts, 'Ly', 2*pi);
    cfg.T = get_option(user_opts, 'l2_verification_T', get_option(user_opts, 'T', 2.0e-3));
    cfg.t0 = get_option(user_opts, 'l2_verification_t0', get_option(user_opts, 't0', 0.0));
    cfg.ntime = get_option(user_opts, 'l2_verification_ntime', ...
        get_option(user_opts, 'ntime', 4));
    cfg.startup_mode = char(get_option(user_opts, 'l2_startup_mode', ...
        'matched_full_parameter_startup'));
    cfg.dt = cfg.T / cfg.ntime;
    cfg.case_opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-11, 'gmres_maxit', 60, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-13, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'full_continuous_forced_initial_guess_policy', 'exact_perturbed', ...
        'full_continuous_forced_initial_perturbation', 1.0e-7));
    if isfield(case_def, 'opts') && isstruct(case_def.opts)
        cfg.case_opts = override_options(cfg.case_opts, case_def.opts);
    else
        cfg.case_opts = apply_case_fields(cfg.case_opts, case_def);
    end
    cfg.case_opts = override_options(cfg.case_opts, user_opts);
    validate_config(cfg);
end

function validate_config(cfg)
    if cfg.Nx < 4 || cfg.Ny < 4
        error('BE2_run_full_forced_L2_verification_case:GridTooSmall', ...
            'Nx and Ny must be at least 4.');
    end
    if cfg.ntime < 2 || cfg.ntime > 32
        error('BE2_run_full_forced_L2_verification_case:BadNtime', ...
            'ntime must be in [2,32] for smoke verification.');
    end
    if cfg.T <= 0 || cfg.dt <= 0
        error('BE2_run_full_forced_L2_verification_case:BadTime', ...
            'T and dt must be positive.');
    end
end

function [state_start, startup_info] = matched_startup_history(t0, dt, ops, params, opts)
    exact0 = BE2_manufactured_qv_solution(t0, ops, params, opts);
    state0 = struct('q_cur', exact0.q, 'v_cur', exact0.v, ...
        'p_cur', exact0.p, 't_cur', t0, 'step', 0);
    startup_opts = opts;
    startup_opts.startup_policy = 'full_parameter_first_order_startup';
    startup_opts.step1_forcing = BE2_continuous_forcing_full_be2_terms( ...
        t0 + dt, ops, params, startup_opts);
    [state_start, startup_info] = BE2_step1_full_parameter_startup_periodic( ...
        state0, ops, params, startup_opts);
    state_start.startup_mode = 'matched_full_parameter_startup';
    state_start.experiment_only = true;
end

function run_info = one_step_run_info(state, startup_info, cfg, ops, params, opts)
    err = BE2_full_continuous_forced_error_norms(state, cfg.t0 + cfg.T, ...
        ops, params, opts);
    run_info = struct();
    run_info.experiment_only = true;
    run_info.success = startup_success(startup_info);
    run_info.num_steps = 1;
    run_info.dt = cfg.dt;
    run_info.T = cfg.T;
    run_info.t_start = cfg.t0;
    run_info.t_final = cfg.t0 + cfg.T;
    run_info.final_errors = err;
    run_info.max_div_after_projection = startup_info.div_after_projection;
    run_info.min_q_distance_to_lower = startup_info.q_margin.min_distance_to_lower;
    run_info.max_residual_reduction_ratio = startup_info.residual_reduction_ratio;
    run_info.max_qbar_projection_count = startup_info.closure_old_projection_count;
    run_info.max_forcing_projection_count = 0;
end

function tf = startup_success(info)
    tf = true;
    if isfield(info, 'success') && ~isempty(info.success)
        tf = tf && logical(info.success);
    elseif isfield(info, 'converged') && ~isempty(info.converged)
        tf = tf && logical(info.converged);
    end
    if isfield(info, 'q_admissible')
        tf = tf && logical(info.q_admissible);
    end
end

function policy = startup_policy_for_mode(mode)
    if strcmp(mode, 'matched_full_parameter_startup')
        policy = 'full_parameter_first_order_startup';
    else
        policy = 'exact_history_control';
    end
end

function opts = apply_case_fields(opts, c)
    names = {'q_amplitude', 'v_amplitude', 'v3_amplitude', ...
        'pressure_amplitude', 'omega', 'q_omega'};
    opt_names = {'manufactured_q_amplitude', 'manufactured_velocity_amplitude', ...
        'manufactured_velocity_v3_amplitude', 'manufactured_pressure_amplitude', ...
        'manufactured_omega', 'manufactured_q_omega'};
    for k = 1:numel(names)
        if isfield(c, names{k}) && ~isempty(c.(names{k}))
            opts.(opt_names{k}) = c.(names{k});
        end
    end
    opts = BE2_default_options(opts);
end

function params = l2_default_params(dt)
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

function value = numeric_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && isnumeric(s.(name)) && ~isempty(s.(name))
        value = s.(name);
    elseif isstruct(s) && isfield(s, name) && islogical(s.(name)) && ~isempty(s.(name))
        value = double(s.(name));
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
