function [result, run_info] = BE2_run_ntime_doubling_case(ntime, opts)
%BE2_RUN_NTIME_DOUBLING_CASE Run one self-convergence smoke case.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    cfg = case_config(ntime, opts);
    ops = BE2_periodic_operators(cfg.Nx, cfg.Ny, cfg.Lx, cfg.Ly);
    params = make_params(cfg.dt, cfg.opts);
    run_opts = cfg.opts;
    run_opts.convergence_max_steps = max(cfg.ntime, cfg.max_steps);

    result = init_result(cfg, ops);
    run_info = init_run_info(cfg);

    try
        state0 = BE2_make_convergence_initial_state(ops, params, run_opts);
        [state_start, startup_info] = BE2_apply_startup_policy(state0, ops, params, run_opts);
        remaining_T = cfg.T - startup_info.startup_dt_consumed;
        if remaining_T < -1.0e-12 * max(1, cfg.T)
            error('BE2_run_ntime_doubling_case:StartupPastFinalTime', ...
                'startup consumed more time than T.');
        end

        if remaining_T > 1.0e-14 * max(1, cfg.T)
            traj_opts = run_opts;
            traj_opts.convergence_T = remaining_T;
            traj_opts.convergence_max_steps = max(cfg.ntime, cfg.max_steps);
            [traj_result, traj_info] = BE2_run_short_newton_smoke_trajectory( ...
                state_start, ops, params, traj_opts);
            state_final = traj_result.final_state;
            history_light = traj_result.history;
        else
            traj_result = struct('final_state', state_start, 'history', struct());
            traj_info = startup_only_info(startup_info, cfg, params);
            state_final = state_start;
            history_light = struct();
        end

        q_margin = BE2_q_margin_diagnostics(state_final.q_cur, run_opts);
        div_after = BE2_periodic_divergence(state_final.v_cur, ops);
        result.state_final = state_final;
        result.vtilde_final = final_vtilde(state_final);
        result.history_light = history_light;
        result.startup_info = startup_info;
        result.traj_info = traj_info;
        result.ops = ops;

        run_info.success = startup_info.success && traj_info.success && ...
            q_margin.is_admissible && all_state_finite(state_final);
        run_info.reason = success_reason(run_info.success, startup_info, traj_info);
        run_info.startup_success = startup_info.success;
        run_info.trajectory_success = traj_info.success;
        run_info.startup_policy = char(run_opts.startup_policy);
        run_info.startup_dt_consumed = startup_info.startup_dt_consumed;
        run_info.num_steps_after_startup = traj_info.num_steps;
        run_info.total_time_steps = round(startup_info.startup_dt_consumed / cfg.dt) + ...
            traj_info.num_steps;
        run_info.q_margin = q_margin;
        run_info.q_margin_min = q_margin.min_distance_to_lower;
        run_info.div_after_projection = rms_norm(div_after);
        run_info.max_div_after_projection = max_safe(traj_info, ...
            'max_div_after_projection', run_info.div_after_projection);
        run_info.max_residual_reduction_ratio = max_safe(traj_info, ...
            'max_residual_reduction_ratio', startup_info.residual_reduction_ratio);
        run_info.solver_iterations = solver_iterations(startup_info, traj_info);
        run_info.stopped_reason = traj_info.stopped_reason;
    catch err
        run_info.success = false;
        run_info.reason = ['case_error:' err.identifier];
        run_info.error_message = err.message;
    end
end

function cfg = case_config(ntime, user_opts)
    cfg = struct();
    cfg.ntime = ntime;
    cfg.Nx = get_option(user_opts, 'ntime_Nx', get_option(user_opts, 'Nx', 4));
    cfg.Ny = get_option(user_opts, 'ntime_Ny', get_option(user_opts, 'Ny', cfg.Nx));
    cfg.Lx = get_option(user_opts, 'Lx', 2*pi);
    cfg.Ly = get_option(user_opts, 'Ly', 2*pi);
    cfg.T = get_option(user_opts, 'ntime_T', get_option(user_opts, 'T', 4.0e-5));
    cfg.max_steps = get_option(user_opts, 'ntime_max_steps', max(ntime, 16));
    cfg.dt = cfg.T / ntime;
    cfg.opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'startup_policy', 'fft_first_order_startup'));
    cfg.opts = override_options(cfg.opts, user_opts);
    cfg.opts.startup_policy = get_option(cfg.opts, 'startup_policy', 'fft_first_order_startup');
    validate_config(cfg);
end

function validate_config(cfg)
    if cfg.ntime < 1 || cfg.ntime ~= round(cfg.ntime)
        error('BE2_run_ntime_doubling_case:BadNtime', ...
            'ntime must be a positive integer.');
    end
    if cfg.T <= 0
        error('BE2_run_ntime_doubling_case:BadT', 'T must be positive.');
    end
    if cfg.Nx < 2 || cfg.Ny < 2
        error('BE2_run_ntime_doubling_case:BadGrid', 'Nx and Ny must be at least 2.');
    end
end

function params = make_params(dt, opts)
    regime = char(get_option(opts, 'be2_parameter_regime', ...
        get_option(opts, 'startup_parameter_regime', 'current')));
    switch regime
        case {'current', 'current_be2_smoke', 'full_be2_smoke'}
            base = struct('dt', dt, 'rho_s', 1.1, ...
                'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
                'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05);
        case {'normalized', 'reference_compatible', 'fft_normalized'}
            base = struct('dt', dt, 'rho_s', 1.1, ...
                'eta', 0.6, 'c', 1.0, 'zeta', 1.0, 'I22', 1.0, 'm0', 1.0, ...
                'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05);
        otherwise
            error('BE2_run_ntime_doubling_case:BadParameterRegime', ...
                'unknown be2_parameter_regime "%s".', regime);
    end
    params = BE2_default_params(base);
end

function result = init_result(cfg, ops)
    result = struct();
    result.experiment_only = true;
    result.ntime = cfg.ntime;
    result.dt = cfg.dt;
    result.T = cfg.T;
    result.Nx = cfg.Nx;
    result.Ny = cfg.Ny;
    result.Lx = cfg.Lx;
    result.Ly = cfg.Ly;
    result.ops = ops;
    result.state_final = struct();
    result.vtilde_final = [];
    result.history_light = struct();
end

function info = init_run_info(cfg)
    info = struct();
    info.experiment_only = true;
    info.ntime = cfg.ntime;
    info.dt = cfg.dt;
    info.T = cfg.T;
    info.Nx = cfg.Nx;
    info.Ny = cfg.Ny;
    info.success = false;
    info.reason = 'not_run';
    info.error_message = '';
end

function info = startup_only_info(startup_info, cfg, params)
    info = struct();
    info.success = startup_info.success;
    info.num_steps = 0;
    info.target_num_steps = 0;
    info.T = cfg.T;
    info.dt = params.dt;
    info.max_div_after_projection = startup_info.div_after_projection;
    info.min_q_distance_to_lower = startup_info.q_margin.min_distance_to_lower;
    info.min_q_distance_to_upper = startup_info.q_margin.min_distance_to_upper;
    info.max_residual_reduction_ratio = startup_info.residual_reduction_ratio;
    info.max_abs_pressure_mean = abs(startup_info.pressure_mean);
    info.all_q_admissible = startup_info.q_admissible;
    info.reasons = {startup_info.reason};
    info.stopped_reason = 'startup_only';
end

function value = final_vtilde(state_final)
    if isfield(state_final, 'v_tilde_new') && ~isempty(state_final.v_tilde_new)
        value = state_final.v_tilde_new;
    else
        value = state_final.v_cur;
    end
end

function text = success_reason(success, startup_info, traj_info)
    if success
        text = 'completed';
    elseif ~startup_info.success
        text = ['startup_failed:' char(get_field(startup_info, 'reason', 'unknown'))];
    elseif ~traj_info.success
        text = ['trajectory_failed:' char(get_field(traj_info, 'stopped_reason', 'unknown'))];
    else
        text = 'final_diagnostics_failed';
    end
end

function n = solver_iterations(startup_info, traj_info)
    n = numeric_field(startup_info, 'newton_iterations', 0) + ...
        numeric_field(traj_info, 'num_steps', 0);
end

function value = max_safe(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name)) && isfinite(s.(name))
        value = s.(name);
    end
end

function value = numeric_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && isnumeric(s.(name)) && ~isempty(s.(name))
        value = s.(name);
    end
end

function tf = all_state_finite(state)
    tf = all(isfinite(state.q_cur(:))) && all(isfinite(state.v_cur(:))) && ...
        all(isfinite(state.p_cur(:)));
end

function out = override_options(out, user_opts)
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
end

function value = get_field(s, name, fallback)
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
