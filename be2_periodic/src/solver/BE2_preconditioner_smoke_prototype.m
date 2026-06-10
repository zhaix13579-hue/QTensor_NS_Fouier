function prec = BE2_preconditioner_smoke_prototype(state, ops, params, opts)
%BE2_PRECONDITIONER_SMOKE_PROTOTYPE Default-off P0 smoke helper.
    if nargin < 1
        state = [];
    end
    if nargin < 2
        ops = [];
    end
    if nargin < 3
        params = [];
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    run_apply = logical(get_value(opts, 'enable_preconditioner_smoke', false));

    prec = empty_prec();
    prec.is_default_off = true;
    prec.type = "right_P0_block_diagonal_spectral_local_smoke";
    prec.right_preconditioned = true;
    prec.uses_exact_jvp = false;
    prec.uses_approximate_inverse = true;
    prec.respects_pressure_projection = true;

    if ~run_apply
        prec.conclusion = "preconditioner_design_only_no_apply";
        return;
    end

    if isempty(ops)
        ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    end
    if isempty(params)
        params = BE2_periodic_params_from_options(opts);
    else
        params = BE2_default_params(params);
    end
    if isempty(state)
        state = BE2_make_periodic_initial_state(ops, params, opts);
    end

    U0 = BE2_initial_guess_second_order(state.q_cur, state.q_prev, ...
        state.v_cur, state.v_prev, ops, params, opts);
    op = BE2_make_jvp_operator_periodic(U0, state.q_cur, state.q_prev, ...
        state.v_cur, state.v_prev, state.p_cur, ops, params, opts);
    rhs = -op.R_base(:);
    restart = opts.gmres_restart;
    tol = opts.gmres_tol;
    maxit = min(opts.gmres_maxit, get_value(opts, ...
        'preconditioner_smoke_maxit', opts.gmres_maxit));

    t_without = tic;
    [d0, ~, ~, iter0] = gmres(op.apply, rhs, restart, tol, maxit);
    without_time = toc(t_without);
    residual0 = norm(BE2_apply_jvp_operator_periodic(op, d0) - rhs, 2);

    t_setup = tic;
    invfun = make_p0_apply(ops, params);
    prec.setup_time = toc(t_setup);
    Afun = @(z) op.apply(invfun(z));
    t_with = tic;
    [z, ~, ~, iter1] = gmres(Afun, rhs, restart, tol, maxit);
    prec.apply_time = toc(t_with);
    d1 = invfun(z);
    residual1 = norm(BE2_apply_jvp_operator_periodic(op, d1) - rhs, 2);

    prec.gmres_iterations_without_prec = iteration_count(iter0);
    prec.gmres_iterations_with_prec = iteration_count(iter1);
    prec.residual_norm_without_prec = residual0;
    prec.residual_norm_with_prec = residual1;
    prec.unpreconditioned_solve_time = without_time;
    if isfinite(residual1) && residual1 <= 10 * max(residual0, eps) && ...
            prec.gmres_iterations_with_prec < prec.gmres_iterations_without_prec
        prec.conclusion = "preconditioner_smoke_promising";
    elseif isfinite(residual1) && residual1 <= 10 * max(residual0, eps)
        prec.conclusion = "preconditioner_smoke_no_benefit";
    else
        prec.conclusion = "preconditioner_smoke_not_equivalent";
    end
end

function invfun = make_p0_apply(ops, params)
    q_scale = 1 ./ max(1.0e-12, 1 + abs(params.dt * params.c));
    v_scale = 1 ./ max(1.0e-12, abs(params.rho_s) + abs(params.dt * params.eta));
    invfun = @(z) apply_scale(z, ops, q_scale, v_scale);
end

function y = apply_scale(z, ops, q_scale, v_scale)
    [q, v] = BE2_unpack_unknown_qv(z, ops);
    y = BE2_pack_unknown_qv(q_scale .* q, v_scale .* v);
end

function prec = empty_prec()
    prec = struct();
    prec.type = "";
    prec.is_default_off = true;
    prec.uses_exact_jvp = false;
    prec.uses_approximate_inverse = true;
    prec.respects_pressure_projection = true;
    prec.setup_time = NaN;
    prec.apply_time = NaN;
    prec.gmres_iterations_without_prec = NaN;
    prec.gmres_iterations_with_prec = NaN;
    prec.residual_norm_without_prec = NaN;
    prec.residual_norm_with_prec = NaN;
    prec.conclusion = "unresolved";
    prec.pressure_diagnostic_only = true;
    prec.production_validated = false;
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
