function [result, run_info] = BE2_run_short_newton_smoke_trajectory(state0, ops, params, opts)
%BE2_RUN_SHORT_NEWTON_SMOKE_TRAJECTORY Short smoke experiment helper.
%   This helper is intentionally limited to small deterministic convergence
%   experiments.  It is not a production time integration API.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_state(state0, ops);

    T = get_option(opts, 'convergence_T', get_option(opts, 'T', params.dt));
    max_steps = get_option(opts, 'convergence_max_steps', 16);
    num_steps = round(T / params.dt);
    if num_steps < 1 || abs(num_steps * params.dt - T) > 1.0e-12 * max(1, T)
        error('BE2_run_short_newton_smoke_trajectory:BadStepCount', ...
            'T must be a positive integer multiple of params.dt.');
    end
    if num_steps > max_steps
        error('BE2_run_short_newton_smoke_trajectory:TooManySteps', ...
            'short smoke experiment requested %d steps, max is %d.', num_steps, max_steps);
    end

    state = state0;
    history = init_history(num_steps);
    success = true;
    stopped_reason = 'completed';
    completed = 0;

    for k = 1:num_steps
        try
            [next_state, step_info] = BE2_step2_newton_smoke( ...
                state.q_prev, state.q_cur, state.v_prev, state.v_cur, ...
                state.p_cur, ops, params, opts);
        catch err
            success = false;
            stopped_reason = ['step_error:' err.identifier];
            break;
        end

        next_state.t_cur = state.t_cur + params.dt;
        next_state.step = state.step + 1;
        history = record_step(history, k, state, next_state, step_info, ops, params, opts);
        completed = k;

        if ~step_info.step_accepted || ~step_info.q_admissible || ...
                ~all_state_finite(next_state)
            success = false;
            stopped_reason = char(step_info.reason);
            state = next_state;
            break;
        end
        state = next_state;
    end

    history = trim_history(history, completed);
    result = struct();
    result.final_state = state;
    result.history = history;

    run_info = struct();
    run_info.success = success;
    run_info.num_steps = completed;
    run_info.target_num_steps = num_steps;
    run_info.T = T;
    run_info.dt = params.dt;
    run_info.max_div_after_projection = safe_max(history.div_after_projection);
    run_info.min_q_distance_to_lower = safe_min(history.q_distance_to_lower);
    run_info.min_q_distance_to_upper = safe_min(history.q_distance_to_upper);
    run_info.max_residual_reduction_ratio = safe_max(history.residual_reduction_ratio);
    run_info.max_abs_pressure_mean = safe_max(abs(history.pressure_mean));
    run_info.all_q_admissible = isempty(history.q_admissible) || all(history.q_admissible);
    run_info.reasons = history.reason;
    run_info.stopped_reason = stopped_reason;
end

function value = get_option(opts, name, fallback)
    value = fallback;
    if isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    end
end

function history = init_history(n)
    history = struct();
    history.step = NaN(n, 1);
    history.t = NaN(n, 1);
    history.residual_reduction_ratio = NaN(n, 1);
    history.q_admissible = false(n, 1);
    history.q_min_lambda = NaN(n, 1);
    history.q_max_lambda = NaN(n, 1);
    history.q_distance_to_lower = NaN(n, 1);
    history.q_distance_to_upper = NaN(n, 1);
    history.q_close_to_boundary = false(n, 1);
    history.vtilde_norm = NaN(n, 1);
    history.vprojected_norm = NaN(n, 1);
    history.projection_correction_norm = NaN(n, 1);
    history.div_before_projection = NaN(n, 1);
    history.div_after_projection = NaN(n, 1);
    history.div_vtilde = NaN(n, 1);
    history.div_vprojected = NaN(n, 1);
    history.pressure_mean = NaN(n, 1);
    history.step_accepted = false(n, 1);
    history.reason = cell(n, 1);
    history.rho_v_term_norm = NaN(n, 1);
    history.adv_v_term_norm = NaN(n, 1);
    history.divN_Iplus_norm = NaN(n, 1);
    history.viscous_term_norm = NaN(n, 1);
    history.divKM4_term_norm = NaN(n, 1);
    history.gradQ_Iplus_norm = NaN(n, 1);
    history.pressure_grad_norm = NaN(n, 1);
    history.velocity_residual_norm = NaN(n, 1);
end

function history = record_step(history, k, old_state, new_state, step_info, ops, params, opts)
    margin = BE2_q_margin_diagnostics(new_state.q_cur, opts);
    correction = new_state.v_cur - new_state.v_tilde_new;
    div_tilde = BE2_periodic_divergence(new_state.v_tilde_new, ops);
    div_projected = BE2_periodic_divergence(new_state.v_cur, ops);
    history.step(k) = get_field(new_state, 'step', k);
    history.t(k) = get_field(new_state, 't_cur', k * params.dt);
    history.residual_reduction_ratio(k) = step_info.residual_reduction_ratio;
    history.q_admissible(k) = step_info.q_admissible;
    history.q_min_lambda(k) = margin.min_lambda;
    history.q_max_lambda(k) = margin.max_lambda;
    history.q_distance_to_lower(k) = margin.min_distance_to_lower;
    history.q_distance_to_upper(k) = margin.min_distance_to_upper;
    history.q_close_to_boundary(k) = margin.is_close_to_boundary;
    history.vtilde_norm(k) = rms_norm(new_state.v_tilde_new);
    history.vprojected_norm(k) = rms_norm(new_state.v_cur);
    history.projection_correction_norm(k) = rms_norm(correction);
    history.div_before_projection(k) = step_info.div_before_projection;
    history.div_after_projection(k) = step_info.div_after_projection;
    history.div_vtilde(k) = rms_norm(div_tilde);
    history.div_vprojected(k) = rms_norm(div_projected);
    history.pressure_mean(k) = step_info.pressure_mean;
    history.step_accepted(k) = step_info.step_accepted;
    history.reason{k} = char(step_info.reason);
    if get_option(opts, 'collect_velocity_term_history', false)
        term_norms = velocity_term_norms(old_state, new_state, ops, params, opts);
        names = fieldnames(term_norms);
        for j = 1:numel(names)
            history.(names{j})(k) = term_norms.(names{j});
        end
    end
end

function term_norms = velocity_term_norms(old_state, new_state, ops, params, opts)
    U = BE2_pack_unknown_qv(new_state.q_cur, new_state.v_tilde_new);
    [R, terms] = BE2_residual_coupled_second_order_periodic( ...
        U, old_state.q_cur, old_state.q_prev, old_state.v_cur, ...
        old_state.v_prev, old_state.p_cur, ops, params, opts);
    [~, Rv] = BE2_unpack_unknown_qv(R, ops);
    dt = params.dt;
    rho_s = params.rho_s;
    c = params.c;
    eta = params.eta;
    term_norms = struct();
    term_norms.rho_v_term_norm = rms_norm(rho_s .* (new_state.v_tilde_new - old_state.v_cur));
    term_norms.adv_v_term_norm = rms_norm(0.5 * rho_s * dt .* ...
        (terms.V.adv_new + terms.V.adv_cur));
    term_norms.divN_Iplus_norm = rms_norm(c * dt .* terms.V.divN_Iplus);
    term_norms.viscous_term_norm = rms_norm(eta * dt .* ...
        (terms.V.visc_new + terms.V.visc_cur));
    term_norms.divKM4_term_norm = rms_norm(terms.V.km4_coeff .* ...
        (terms.V.divKM4_new + terms.V.divKM4_cur));
    term_norms.gradQ_Iplus_norm = rms_norm(dt .* terms.V.gradQ_Iplus);
    term_norms.pressure_grad_norm = rms_norm(dt .* terms.V.gradp);
    term_norms.velocity_residual_norm = rms_norm(Rv);
end

function value = get_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function history = trim_history(history, n)
    names = fieldnames(history);
    for k = 1:numel(names)
        value = history.(names{k});
        history.(names{k}) = value(1:n, :);
    end
end

function tf = all_state_finite(state)
    tf = all(isfinite(state.q_prev(:))) && all(isfinite(state.q_cur(:))) && ...
        all(isfinite(state.v_prev(:))) && all(isfinite(state.v_cur(:))) && ...
        all(isfinite(state.p_cur(:)));
end

function value = safe_max(x)
    if isempty(x)
        value = NaN;
    else
        value = max(x(:));
    end
end

function value = safe_min(x)
    if isempty(x)
        value = NaN;
    else
        value = min(x(:));
    end
end

function value = rms_norm(x)
    value = sqrt(mean(x(:).^2));
end

function validate_state(state, ops)
    if ~isequal(size(state.q_prev), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state.q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_run_short_newton_smoke_trajectory:BadQShape', ...
            'q fields must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state.v_prev), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_run_short_newton_smoke_trajectory:BadVShape', ...
            'v fields must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(state.p_cur), [ops.Ny, ops.Nx])
        error('BE2_run_short_newton_smoke_trajectory:BadPShape', ...
            'p_cur must be Ny-by-Nx.');
    end
end
