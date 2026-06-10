function [state_new, step_info] = BE2_step2_newton_smoke( ...
    q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, opts)
%BE2_STEP2_NEWTON_SMOKE Experimental one-step interface using Newton smoke solve.
%   The nonlinear residual solve is completed before the periodic pressure
%   projection is applied.  This smoke helper is for small diagnostic tests.
    if nargin < 7 || isempty(params)
        params = struct();
    end
    if nargin < 8 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(q_prev, q_cur, v_prev, v_cur, p_cur, ops);
    prof = BE2_periodic_profile_context(opts);

    U0 = BE2_initial_guess_second_order(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    [U_sol, solve_info] = BE2_newton_smoke_solve( ...
        U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_sol, ops);

    div_before = BE2_periodic_divergence(v_tilde_new, ops);
    if prof.enabled && opts.profile_projection
        proj_fun = @() BE2_project_velocity_second_order(v_tilde_new, ...
            p_cur, ops, params);
        [v_new, p_new, proj_info] = BE2_periodic_timed_function_call( ...
            proj_fun, prof, 'projection');
    else
        [v_new, p_new, proj_info] = BE2_project_velocity_second_order( ...
            v_tilde_new, p_cur, ops, params);
    end
    div_after = BE2_periodic_divergence(v_new, ops);
    q_margin = BE2_q_margin_diagnostics(q_new, opts);

    state_new = struct();
    state_new.q_prev = q_cur;
    state_new.q_cur = q_new;
    state_new.v_prev = v_cur;
    state_new.v_cur = v_new;
    state_new.p_cur = p_new;
    state_new.v_tilde_new = v_tilde_new;

    div_before_norm = norm(div_before(:), 2);
    div_after_norm = norm(div_after(:), 2);

    step_info = struct();
    step_info.solve_info = solve_info;
    step_info.proj_info = proj_info;
    step_info.initial_residual_norm = solve_info.initial_residual_norm;
    step_info.final_residual_norm = solve_info.final_residual_norm;
    step_info.residual_reduction_ratio = solve_info.residual_reduction_ratio;
    step_info.div_before_projection = div_before_norm;
    step_info.div_after_projection = div_after_norm;
    step_info.div_reduction_ratio = div_after_norm / max(1, div_before_norm);
    step_info.pressure_mean = mean(p_new(:));
    step_info.q_margin = q_margin;
    step_info.q_admissible = q_margin.is_admissible;
    step_info.used_analytic_jvp = solve_info.used_analytic_jvp;
    step_info.step_accepted = step_accepted(step_info);
    step_info.reason = solve_info.reason;
end

function tf = step_accepted(step_info)
    tf = step_info.used_analytic_jvp && step_info.q_admissible && ...
        isfinite(step_info.final_residual_norm) && ...
        step_info.final_residual_norm < step_info.initial_residual_norm && ...
        isfinite(step_info.div_after_projection) && ...
        all(isfinite([step_info.pressure_mean, step_info.div_reduction_ratio]));
end

function validate_inputs(q_prev, q_cur, v_prev, v_cur, p_cur, ops)
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_step2_newton_smoke:InvalidQCur', 'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_step2_newton_smoke:InvalidQPrev', 'q_prev must match q_cur.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_step2_newton_smoke:InvalidVCur', 'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_step2_newton_smoke:InvalidVPrev', 'v_prev must match v_cur.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_step2_newton_smoke:InvalidPressure', 'p_cur must be Ny-by-Nx.');
    end
end
