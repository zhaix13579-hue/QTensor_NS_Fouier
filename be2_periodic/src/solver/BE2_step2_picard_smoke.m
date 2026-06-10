function [state_new, step_info] = BE2_step2_picard_smoke( ...
    q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, opts)
%BE2_STEP2_PICARD_SMOKE Experimental one-step interface using Picard smoke solve.
%   This is not a final time stepper.  It only exercises the residual,
%   Picard smoke iteration, and the existing periodic pressure projection on
%   small test problems.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 8 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    U0 = BE2_initial_guess_second_order(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    [U_sol, solve_info] = BE2_picard_smoke_solve( ...
        U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_sol, ops);

    div_before = BE2_periodic_divergence(v_tilde_new, ops);
    [v_new, p_new, proj_info] = BE2_project_velocity_second_order(v_tilde_new, p_cur, ops, params);
    div_after = BE2_periodic_divergence(v_new, ops);
    [q_ok, q_info] = BE2_is_qfield_admissible(q_new, opts);

    state_new = struct();
    state_new.q_prev = q_cur;
    state_new.q_cur = q_new;
    state_new.v_prev = v_cur;
    state_new.v_cur = v_new;
    state_new.p_cur = p_new;
    state_new.v_tilde_new = v_tilde_new;

    step_info = struct();
    step_info.solve_info = solve_info;
    step_info.proj_info = proj_info;
    step_info.div_before_projection = norm(div_before(:), 2);
    step_info.div_after_projection = norm(div_after(:), 2);
    step_info.q_admissibility = q_info;
    step_info.q_admissible = q_ok;
end
