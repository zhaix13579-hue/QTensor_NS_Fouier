function [state_new, step_info] = BE2_step_periodic_second_order(state_old, ops, params, opts)
%BE2_STEP_PERIODIC_SECOND_ORDER Production-candidate periodic BE2 step.
%   This is an interface wrapper around the verified second-order residual,
%   analytic JVP, Newton/GMRES proposal path, closure, and pressure projection.
    t_start = tic;
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    params = BE2_default_params(params);
    params.dt = opts.dt;
    validate_state_old(state_old, ops);

    state_new = state_old;
    closure_info = empty_closure_diag();
    reason = 'not_started';
    success = false;

    try
        if opts.debug_force_closure_failure
            error('BE2_step_periodic_second_order:ForcedClosureFailure', ...
                'forced closure failure for failure-policy test.');
        end
        if opts.use_step_local_closure_cache || opts.use_step_local_derivative_cache
            step_cache = BE2_make_step_local_cache(state_old, ops, params, opts);
            opts.step_local_cache = step_cache;
            ctx = step_cache.ctx;
        else
            ctx = BE2_make_Q_residual_context_periodic(state_old.q_cur, ...
                state_old.q_prev, state_old.v_cur, state_old.v_prev, ops, params, opts);
        end
        closure_info = ctx.closure.closure_info;
        [state_new, raw] = BE2_step2_newton_smoke(state_old.q_prev, state_old.q_cur, ...
            state_old.v_prev, state_old.v_cur, state_old.p_cur, ops, params, opts);
        state_new.t_cur = get_state_time(state_old) + params.dt;
        state_new.step = get_state_step(state_old) + 1;
        state_new.metadata = struct('production_candidate', true, ...
            'stepper', 'BE2_step_periodic_second_order');
        if opts.pressure_zero_mean
            state_new.p_cur = state_new.p_cur - mean(state_new.p_cur(:));
        end
        step_info = normalize_step_info(raw, closure_info, t_start, opts);
        return;
    catch err
        reason = classify_error(err);
        if startsWith(string(reason), "closure_failure") && ~opts.stop_on_closure_failure
            success = false;
        end
    end

    step_info = failed_step_info(state_old, closure_info, reason, success, t_start);
end

function info = normalize_step_info(raw, closure_info, t_start, opts)
    solve = raw.solve_info;
    rel_res = raw.final_residual_norm / max(1, raw.initial_residual_norm);
    newton_ok = logical(solve.converged) || ...
        raw.final_residual_norm <= opts.newton_abs_tol || rel_res <= opts.newton_tol;
    q_ok = logical(raw.q_admissible);
    div_ok = raw.div_after_projection <= opts.divergence_failure_threshold;
    success = logical(raw.step_accepted) && newton_ok && q_ok && div_ok;
    reason = raw.reason;
    if ~newton_ok
        reason = ['newton_failure:' char(raw.reason)];
    elseif ~q_ok
        reason = 'q_inadmissible_after_step';
    elseif ~div_ok
        reason = 'projection_divergence_too_large';
    elseif success
        reason = 'accepted';
    end

    info = raw;
    info.success = success;
    info.reason = reason;
    info.newton_iterations = solve.iterations;
    info.gmres_iterations = sum(solve.gmres_iters(isfinite(solve.gmres_iters)));
    info.q_margin_min = raw.q_margin.min_distance_to_lower;
    info.qbar_projection_count = get_nested(closure_info, 'projection_count', ...
        get_nested(raw, 'projection_count', NaN));
    info.closure = closure_summary(closure_info);
    info.used_second_order_projection = true;
    info.runtime = toc(t_start);
    info.pressure_mean = raw.pressure_mean;
end

function info = failed_step_info(state_old, closure_info, reason, success, t_start)
    q_margin = safe_q_margin(state_old);
    info = struct();
    info.success = success;
    info.reason = char(reason);
    info.newton_iterations = 0;
    info.gmres_iterations = 0;
    info.initial_residual_norm = NaN;
    info.final_residual_norm = NaN;
    info.residual_reduction_ratio = NaN;
    info.q_admissible = q_margin.is_admissible;
    info.q_margin_min = q_margin.min_distance_to_lower;
    info.qbar_projection_count = get_nested(closure_info, 'projection_count', NaN);
    info.div_before_projection = NaN;
    info.div_after_projection = NaN;
    info.pressure_mean = finite_mean(state_old.p_cur(:));
    info.closure = closure_summary(closure_info);
    info.used_analytic_jvp = true;
    info.used_second_order_projection = false;
    info.runtime = toc(t_start);
end

function value = finite_mean(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = mean(x);
    end
end

function s = closure_summary(info)
    s = struct();
    s.max_closure_iter = get_nested(info, 'max_closure_iter', NaN);
    s.max_closure_grad_norm = get_nested(info, 'max_closure_grad_norm', NaN);
    s.closure_failure_count = get_nested(info, 'closure_failure_count', NaN);
    s.closure_reset_count = get_nested(info, 'closure_reset_count', NaN);
    s.closure_line_search_failure_count = get_nested(info, ...
        'closure_line_search_failure_count', NaN);
    s.closure_invalid_direction_count = get_nested(info, ...
        'closure_invalid_direction_count', NaN);
    s.min_distance_to_lower = get_nested(info, 'min_distance_to_lower', NaN);
    s.min_distance_to_upper = get_nested(info, 'min_distance_to_upper', NaN);
end

function value = get_nested(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function reason = classify_error(err)
    msg = lower([err.identifier ' ' err.message]);
    if contains(msg, 'closure') || contains(msg, 'm4tensor') || contains(msg, 'quasi')
        reason = ['closure_failure:' err.identifier];
    elseif contains(msg, 'admissible')
        reason = ['q_inadmissible:' err.identifier];
    else
        reason = ['step_failure:' err.identifier];
    end
end

function q_margin = safe_q_margin(state_old)
    try
        q_margin = BE2_q_margin_diagnostics(state_old.q_cur, struct());
    catch
        q_margin = struct('is_admissible', false, ...
            'min_distance_to_lower', NaN);
    end
end

function info = empty_closure_diag()
    info = struct('max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
        'closure_failure_count', NaN, 'closure_reset_count', NaN, ...
        'closure_line_search_failure_count', NaN, ...
        'closure_invalid_direction_count', NaN, ...
        'min_distance_to_lower', NaN, 'min_distance_to_upper', NaN, ...
        'projection_count', NaN);
end

function t = get_state_time(state)
    t = 0;
    if isfield(state, 't_cur') && ~isempty(state.t_cur)
        t = state.t_cur;
    end
end

function k = get_state_step(state)
    k = 0;
    if isfield(state, 'step') && ~isempty(state.step)
        k = state.step;
    end
end

function validate_state_old(state_old, ops)
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur'};
    for k = 1:numel(required)
        if ~isstruct(state_old) || ~isfield(state_old, required{k})
            error('BE2_step_periodic_second_order:MissingStateField', ...
                'state_old.%s is required.', required{k});
        end
    end
    if ~isequal(size(state_old.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state_old.q_prev), [ops.Ny, ops.Nx, 5])
        error('BE2_step_periodic_second_order:InvalidQ', ...
            'q fields must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state_old.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state_old.v_prev), [ops.Ny, ops.Nx, 3])
        error('BE2_step_periodic_second_order:InvalidV', ...
            'v fields must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(state_old.p_cur), [ops.Ny, ops.Nx])
        error('BE2_step_periodic_second_order:InvalidPressure', ...
            'p_cur must be Ny-by-Nx.');
    end
end
