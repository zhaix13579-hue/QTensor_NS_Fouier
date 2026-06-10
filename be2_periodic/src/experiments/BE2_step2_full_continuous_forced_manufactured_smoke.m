function [state_new, step_info] = BE2_step2_full_continuous_forced_manufactured_smoke( ...
    state_old, dt, ops, params, opts)
%BE2_STEP2_FULL_CONTINUOUS_FORCED_MANUFACTURED_SMOKE One full forced step.
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    params.dt = dt;
    opts = BE2_default_options(opts);
    validate_state_old(state_old, ops);

    tn = state_old.t_cur;
    forcing_mid = BE2_continuous_forcing_full_be2_terms(tn + 0.5 * dt, ...
        ops, params, opts);
    U0 = make_initial_guess(state_old, tn, dt, ops, params, opts);
    [U_sol, solve_info] = BE2_newton_smoke_solve_full_continuous_forced( ...
        U0, state_old.q_cur, state_old.q_prev, state_old.v_cur, ...
        state_old.v_prev, state_old.p_cur, forcing_mid, ops, params, opts);
    [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_sol, ops);

    div_before = BE2_periodic_divergence(v_tilde_new, ops);
    [v_new, p_new, proj_info] = BE2_project_velocity_second_order( ...
        v_tilde_new, state_old.p_cur, ops, params);
    div_after = BE2_periodic_divergence(v_new, ops);

    state_new = struct();
    state_new.q_prev = state_old.q_cur;
    state_new.q_cur = q_new;
    state_new.v_prev = state_old.v_cur;
    state_new.v_cur = v_new;
    state_new.p_cur = p_new;
    state_new.v_tilde_new = v_tilde_new;
    state_new.t_cur = tn + dt;
    state_new.step = get_state_step(state_old) + 1;
    state_new.experiment_only = true;

    [R_final, final_terms] = BE2_residual_coupled_full_continuous_forced_experiment( ...
        U_sol, state_old.q_cur, state_old.q_prev, state_old.v_cur, ...
        state_old.v_prev, state_old.p_cur, forcing_mid, ops, params, opts);
    q_margin = BE2_q_margin_diagnostics(q_new, opts);
    err = BE2_full_continuous_forced_error_norms(state_new, tn + dt, ...
        ops, params, opts);

    div_before_norm = norm(div_before(:), 2);
    div_after_norm = norm(div_after(:), 2);
    forcing_norm = sqrt(norm(forcing_mid.f_Q(:), 2).^2 + norm(forcing_mid.f_v(:), 2).^2);

    step_info = struct();
    step_info.experiment_only = true;
    step_info.model = forcing_mid.model;
    step_info.tn = tn;
    step_info.dt = dt;
    step_info.forcing_mid = forcing_mid;
    step_info.solve_info = solve_info;
    step_info.proj_info = proj_info;
    step_info.final_terms = final_terms;
    step_info.initial_residual_norm = solve_info.initial_residual_norm;
    step_info.final_residual_norm = norm(R_final(:), 2);
    step_info.residual_reduction_ratio = step_info.final_residual_norm / ...
        max(step_info.initial_residual_norm, eps);
    step_info.q_error = err.q_l2;
    step_info.v_error = err.v_l2;
    step_info.vtilde_error = err.vtilde_l2;
    step_info.p_zero_mean_error = err.p_zero_mean_l2;
    step_info.gradp_error = err.gradp_l2;
    step_info.errors = err;
    step_info.div_before_projection = div_before_norm;
    step_info.div_after_projection = div_after_norm;
    step_info.div_reduction_ratio = div_after_norm / max(1, div_before_norm);
    step_info.pressure_mean = mean(p_new(:));
    step_info.q_margin = q_margin;
    step_info.q_admissible = q_margin.is_admissible;
    step_info.qbar_projection_count = final_terms.projection_count;
    step_info.forcing_projection_count = forcing_mid.projection_count;
    step_info.used_analytic_jvp = solve_info.used_analytic_jvp;
    step_info.forcing_norm = forcing_norm;
    step_info.step_accepted = step_accepted(step_info);
    step_info.reason = solve_info.reason;
end

function U0 = make_initial_guess(state_old, tn, dt, ops, params, opts)
    policy = char(get_option(opts, 'full_continuous_forced_initial_guess_policy', ...
        'exact_perturbed'));
    switch policy
        case 'exact_perturbed'
            [q_guess, vtilde_guess] = exact_unknown(tn + dt, dt, ops, params, opts);
            amp = get_option(opts, 'full_continuous_forced_initial_perturbation', 1.0e-7);
            [dq, dv] = deterministic_perturbation(ops);
            q_guess = q_guess + amp .* dq;
            vtilde_guess = vtilde_guess + amp .* dv;
            U0 = BE2_pack_unknown_qv(q_guess, vtilde_guess);
        case 'exact'
            [q_guess, vtilde_guess] = exact_unknown(tn + dt, dt, ops, params, opts);
            U0 = BE2_pack_unknown_qv(q_guess, vtilde_guess);
        case 'history'
            U0 = BE2_initial_guess_second_order(state_old.q_cur, state_old.q_prev, ...
                state_old.v_cur, state_old.v_prev, ops, params, opts);
        case 'copy_current'
            U0 = BE2_pack_unknown_qv(state_old.q_cur, state_old.v_cur);
        otherwise
            error('BE2_step2_full_continuous_forced_manufactured_smoke:BadInitialGuessPolicy', ...
                'unknown full_continuous_forced_initial_guess_policy.');
    end
end

function [q_exact, v_tilde_exact] = exact_unknown(t_new, dt, ops, params, opts)
    exact_new = BE2_manufactured_qv_solution(t_new, ops, params, opts);
    exact_cur = BE2_manufactured_qv_solution(t_new - dt, ops, params, opts);
    dp = exact_new.p - exact_cur.p;
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    v_tilde_exact = exact_new.v;
    v_tilde_exact(:, :, 1) = v_tilde_exact(:, :, 1) + dt / (2 * params.rho_s) * dpx;
    v_tilde_exact(:, :, 2) = v_tilde_exact(:, :, 2) + dt / (2 * params.rho_s) * dpy;
    q_exact = exact_new.q;
end

function [dq, dv] = deterministic_perturbation(ops)
    dq = zeros(ops.Ny, ops.Nx, 5);
    dv = zeros(ops.Ny, ops.Nx, 3);
    dq(:, :, 1) = sin(ops.X + 0.13) .* sin(ops.Y - 0.17);
    dq(:, :, 2) = 0.7 .* cos(ops.X - 0.21) .* sin(ops.Y + 0.19);
    dq(:, :, 3) = 0.5 .* sin(ops.X + ops.Y + 0.11);
    dq(:, :, 4) = 0.4 .* cos(ops.X - ops.Y - 0.07);
    dq(:, :, 5) = 0.3 .* sin(2 .* ops.X - ops.Y + 0.23);
    dv(:, :, 1) = sin(ops.X + 0.31) .* cos(ops.Y - 0.29);
    dv(:, :, 2) = 0.8 .* cos(ops.X - 0.37) .* sin(ops.Y + 0.41);
    dv(:, :, 3) = 0.6 .* sin(ops.X + ops.Y - 0.43);
    scale = max(1, norm(BE2_pack_unknown_qv(dq, dv), 2));
    dq = dq ./ scale;
    dv = dv ./ scale;
end

function tf = step_accepted(step_info)
    tf = step_info.used_analytic_jvp && step_info.q_admissible && ...
        isfinite(step_info.final_residual_norm) && ...
        step_info.final_residual_norm <= max(step_info.initial_residual_norm, eps) && ...
        step_info.qbar_projection_count == 0 && ...
        step_info.forcing_projection_count == 0 && ...
        isfinite(step_info.div_after_projection) && ...
        all(isfinite([step_info.pressure_mean, step_info.div_reduction_ratio, ...
        step_info.q_error, step_info.v_error, step_info.vtilde_error]));
end

function n = get_state_step(state_old)
    n = 0;
    if isfield(state_old, 'step') && ~isempty(state_old.step)
        n = state_old.step;
    end
end

function validate_state_old(state_old, ops)
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 't_cur'};
    for k = 1:numel(required)
        if ~isfield(state_old, required{k})
            error('BE2_step2_full_continuous_forced_manufactured_smoke:MissingStateField', ...
                'state_old missing %s.', required{k});
        end
    end
    if ~isequal(size(state_old.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state_old.q_prev), [ops.Ny, ops.Nx, 5])
        error('BE2_step2_full_continuous_forced_manufactured_smoke:BadQShape', ...
            'q history must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state_old.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state_old.v_prev), [ops.Ny, ops.Nx, 3])
        error('BE2_step2_full_continuous_forced_manufactured_smoke:BadVShape', ...
            'v history must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(state_old.p_cur), [ops.Ny, ops.Nx])
        error('BE2_step2_full_continuous_forced_manufactured_smoke:BadPShape', ...
            'p_cur must be Ny-by-Nx.');
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
