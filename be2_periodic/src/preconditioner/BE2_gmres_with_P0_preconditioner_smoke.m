function presult = BE2_gmres_with_P0_preconditioner_smoke(opts)
%BE2_GMRES_WITH_P0_PRECONDITIONER_SMOKE Compare no-prec vs P0 right GMRES.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 4);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    opts.use_P0_preconditioner = false;
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    op = BE2_make_jvp_operator_periodic(U0, state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, state0.p_cur, ops, params, opts);
    rhs = -op.R_base(:);
    restart = opts.gmres_restart;
    tol = opts.gmres_tol;
    maxit = min(opts.gmres_maxit, get_value(opts, 'P0_smoke_maxit', ...
        opts.gmres_maxit));

    t_without = tic;
    [d0, flag0, relres0, iter0] = gmres(op.apply, rhs, restart, tol, maxit);
    runtime_without = toc(t_without);
    linear0 = norm(BE2_apply_jvp_operator_periodic(op, d0) - rhs, 2);
    nonlinear0 = residual_after(U0, d0, state0, ops, params, opts);

    step_cache = BE2_make_step_local_cache(state0, ops, params, opts);
    t_setup = tic;
    prec = BE2_make_P0_spectral_local_preconditioner(state0, ...
        step_cache, struct(), ops, params, opts);
    setup_time = toc(t_setup);
    apply_count = 0;
    apply_time = 0;
    invfun = @(z) timed_prec_apply(z);
    Afun = @(z) op.apply(invfun(z));
    t_with = tic;
    [z, flag1, relres1, iter1] = gmres(Afun, rhs, restart, tol, maxit);
    runtime_with = toc(t_with);
    d1 = invfun(z);
    linear1 = norm(BE2_apply_jvp_operator_periodic(op, d1) - rhs, 2);
    nonlinear1 = residual_after(U0, d1, state0, ops, params, opts);

    presult = struct();
    presult.gmres_iterations_without_prec = iteration_count(iter0);
    presult.gmres_iterations_with_prec = iteration_count(iter1);
    presult.linear_residual_without_prec = linear0;
    presult.linear_residual_with_prec = linear1;
    presult.gmres_flag_without_prec = flag0;
    presult.gmres_flag_with_prec = flag1;
    presult.gmres_relres_without_prec = relres0;
    presult.gmres_relres_with_prec = relres1;
    presult.newton_residual_after_step_without_prec = nonlinear0;
    presult.newton_residual_after_step_with_prec = nonlinear1;
    presult.runtime_without_prec = runtime_without;
    presult.runtime_with_prec = runtime_with;
    presult.prec_setup_time = setup_time;
    presult.prec_apply_time = apply_time;
    presult.prec_apply_count = apply_count;
    presult.success = isfinite(linear0) && isfinite(linear1) && ...
        linear1 <= max(1.0e-8, 100 * max(linear0, eps));
    presult.reason = recommendation_reason(presult);
    presult.exact_jvp_unchanged = true;
    presult.preconditioner_replaces_jvp = false;
    presult.production_validated = false;
    presult.pressure_diagnostic_only = true;

    function y = timed_prec_apply(z0)
        t_apply = tic;
        y = BE2_apply_P0_spectral_local_preconditioner(prec, z0);
        apply_time = apply_time + toc(t_apply);
        apply_count = apply_count + 1;
    end
end

function n = residual_after(U0, dU, state0, ops, params, opts)
    R = BE2_residual_coupled_second_order_periodic(U0 + dU, ...
        state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, ops, params, opts);
    n = norm(R(:), 2);
end

function reason = recommendation_reason(p)
    if ~p.success
        reason = "P0_not_equivalent_enough_for_smoke";
    elseif p.gmres_iterations_with_prec < p.gmres_iterations_without_prec && ...
            p.runtime_with_prec < p.runtime_without_prec
        reason = "P0_promising_iterations_and_runtime";
    elseif p.gmres_iterations_with_prec < p.gmres_iterations_without_prec
        reason = "P0_mathematically_promising_needs_optimization";
    else
        reason = "P0_insufficient_or_inconclusive";
    end
end

function n = iteration_count(iter)
    if isempty(iter)
        n = NaN;
    else
        n = sum(double(iter(:)));
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
