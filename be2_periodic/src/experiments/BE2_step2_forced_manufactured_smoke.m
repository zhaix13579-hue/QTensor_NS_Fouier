function [state_new, step_info] = BE2_step2_forced_manufactured_smoke( ...
    state_old, tn, dt, ops, params, opts)
%BE2_STEP2_FORCED_MANUFACTURED_SMOKE One forced manufactured smoke step.
%   Experiment-only step using forced residual and existing pressure
%   projection.  It is not a production stepper or trajectory runner.
    if nargin < 5 || isempty(params)
        params = struct();
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    params.dt = dt;
    opts = BE2_default_options(opts);

    forcing = BE2_evaluate_manufactured_forcing(tn, dt, ops, params, opts);
    if nargin < 1 || isempty(state_old)
        state_old = exact_state_old(forcing, tn);
    end
    validate_state_old(state_old, ops);

    U0 = make_initial_guess(state_old, forcing, ops, params, opts);
    [U_sol, solve_info] = BE2_newton_smoke_solve_forced_experiment( ...
        U0, state_old.q_cur, state_old.q_prev, state_old.v_cur, ...
        state_old.v_prev, state_old.p_cur, forcing, ops, params, opts);
    [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_sol, ops);

    div_before = BE2_periodic_divergence(v_tilde_new, ops);
    [v_new, p_new, proj_info] = BE2_project_velocity_second_order( ...
        v_tilde_new, state_old.p_cur, ops, params);
    div_after = BE2_periodic_divergence(v_new, ops);
    q_margin = BE2_q_margin_diagnostics(q_new, opts);
    err = manufactured_step_errors(q_new, v_tilde_new, v_new, p_new, ...
        forcing, ops, params, opts);

    [R_final, forced_terms] = BE2_residual_coupled_forced_experiment( ...
        U_sol, state_old.q_cur, state_old.q_prev, state_old.v_cur, ...
        state_old.v_prev, state_old.p_cur, forcing, ops, params, opts);

    state_new = struct();
    state_new.q_prev = state_old.q_cur;
    state_new.q_cur = q_new;
    state_new.v_prev = state_old.v_cur;
    state_new.v_cur = v_new;
    state_new.p_cur = p_new;
    state_new.v_tilde_new = v_tilde_new;
    state_new.t_cur = tn + dt;
    state_new.step = get_state_step(state_old) + 1;

    div_before_norm = norm(div_before(:), 2);
    div_after_norm = norm(div_after(:), 2);

    step_info = struct();
    step_info.experiment_only = true;
    step_info.forcing = forcing;
    step_info.solve_info = solve_info;
    step_info.proj_info = proj_info;
    step_info.forced_terms = forced_terms;
    step_info.initial_residual_norm = solve_info.initial_residual_norm;
    step_info.final_residual_norm = norm(R_final(:), 2);
    step_info.residual_reduction_ratio = step_info.final_residual_norm / ...
        max(step_info.initial_residual_norm, eps);
    step_info.div_before_projection = div_before_norm;
    step_info.div_after_projection = div_after_norm;
    step_info.div_reduction_ratio = div_after_norm / max(1, div_before_norm);
    step_info.pressure_mean = mean(p_new(:));
    step_info.q_margin = q_margin;
    step_info.q_admissible = q_margin.is_admissible;
    step_info.used_analytic_jvp = solve_info.used_analytic_jvp;
    step_info.step_accepted = step_accepted(step_info);
    step_info.reason = solve_info.reason;
    step_info.errors = err;
end

function U0 = make_initial_guess(state_old, forcing, ops, params, opts)
    policy = get_option(opts, 'forced_initial_guess_policy', 'perturbed_exact');
    switch char(policy)
        case 'exact'
            U0 = forcing.U_exact;
        case 'history'
            U0 = BE2_initial_guess_second_order(state_old.q_cur, state_old.q_prev, ...
                state_old.v_cur, state_old.v_prev, ops, params, opts);
        case 'perturbed_exact'
            scale = get_option(opts, 'forced_initial_perturbation', 1.0e-7);
            U0 = forcing.U_exact + scale * deterministic_direction(ops);
        otherwise
            error('BE2_step2_forced_manufactured_smoke:BadInitialGuessPolicy', ...
                'unknown forced_initial_guess_policy.');
    end
end

function dU = deterministic_direction(ops)
    X = ops.X;
    Y = ops.Y;
    dq = zeros(ops.Ny, ops.Nx, 5);
    dv = zeros(ops.Ny, ops.Nx, 3);
    dq(:, :, 1) = sin(X + 0.1) .* sin(Y - 0.2);
    dq(:, :, 2) = 0.7 * cos(X - 0.3) .* sin(Y + 0.4);
    dq(:, :, 3) = 0.5 * sin(X + Y);
    dq(:, :, 4) = 0.4 * cos(X - Y);
    dq(:, :, 5) = 0.3 * sin(2 * X - Y);
    dv(:, :, 1) = sin(X) .* cos(Y);
    dv(:, :, 2) = 0.8 * cos(X) .* sin(Y);
    dv(:, :, 3) = 0.6 * sin(X + Y);
    dU = BE2_pack_unknown_qv(dq, dv);
    dU = dU / max(1, norm(dU(:), 2));
end

function err = manufactured_step_errors(q_new, v_tilde_new, v_new, p_new, ...
        forcing, ops, params, opts)
    dq = q_new - forcing.q_new_exact;
    dvtilde = v_tilde_new - forcing.v_tilde_new_exact;
    vperr = BE2_manufactured_velocity_error_norms(v_new, p_new, ...
        forcing.exact_new, ops, params, opts);
    err = struct();
    err.q_l2 = rms_norm(dq);
    err.q_linf = max(abs(dq(:)));
    err.v_l2 = vperr.v_l2;
    err.v_linf = vperr.v_linf;
    err.vtilde_l2 = rms_norm(dvtilde);
    err.vtilde_linf = max(abs(dvtilde(:)));
    err.p_zero_mean_l2 = vperr.p_zero_mean_l2;
    err.p_zero_mean_linf = vperr.p_zero_mean_linf;
    err.gradp_l2 = vperr.gradp_l2;
    err.gradp_linf = vperr.gradp_linf;
    err.div_v_l2 = vperr.div_v_l2;
    err.div_v_linf = vperr.div_v_linf;
    err.combined_qv_l2 = sqrt(err.q_l2.^2 + err.v_l2.^2);
end

function state = exact_state_old(forcing, tn)
    state = struct();
    state.q_prev = forcing.q_prev_exact;
    state.q_cur = forcing.q_cur_exact;
    state.v_prev = forcing.v_prev_exact;
    state.v_cur = forcing.v_cur_exact;
    state.p_cur = forcing.p_cur_exact;
    state.t_cur = tn;
    state.step = 0;
end

function tf = step_accepted(step_info)
    tf = step_info.used_analytic_jvp && step_info.q_admissible && ...
        isfinite(step_info.final_residual_norm) && ...
        step_info.final_residual_norm <= max(step_info.initial_residual_norm, eps) && ...
        isfinite(step_info.div_after_projection) && ...
        all(isfinite([step_info.pressure_mean, step_info.div_reduction_ratio]));
end

function n = get_state_step(state_old)
    n = 0;
    if isfield(state_old, 'step') && ~isempty(state_old.step)
        n = state_old.step;
    end
end

function validate_state_old(state_old, ops)
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur'};
    for k = 1:numel(required)
        if ~isfield(state_old, required{k})
            error('BE2_step2_forced_manufactured_smoke:MissingStateField', ...
                'state_old missing %s.', required{k});
        end
    end
    if ~isequal(size(state_old.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state_old.q_prev), [ops.Ny, ops.Nx, 5])
        error('BE2_step2_forced_manufactured_smoke:BadQShape', ...
            'q history must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state_old.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state_old.v_prev), [ops.Ny, ops.Nx, 3])
        error('BE2_step2_forced_manufactured_smoke:BadVShape', ...
            'v history must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(state_old.p_cur), [ops.Ny, ops.Nx])
        error('BE2_step2_forced_manufactured_smoke:BadPShape', ...
            'p_cur must be Ny-by-Nx.');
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
