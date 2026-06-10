function pmat = BE2_preconditioner_smoke_matrix_round52(opts)
%BE2_PRECONDITIONER_SMOKE_MATRIX_ROUND52 Smoke-test Round 52 candidates.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 4);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    opts.use_round52_preconditioner = false;
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    step_cache = BE2_make_step_local_cache(state0, ops, params, opts);
    op = BE2_make_jvp_operator_periodic(U0, state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, state0.p_cur, ops, params, opts);
    rhs = -op.R_base(:);
    restart = opts.gmres_restart;
    tol = opts.gmres_tol;
    maxit = min(opts.gmres_maxit, get_value(opts, ...
        'round52_preconditioner_smoke_maxit', opts.gmres_maxit));

    baseline = run_unpreconditioned(op, rhs, U0, state0, ops, params, opts, ...
        restart, tol, maxit);
    family = BE2_preconditioner_candidate_family_round52(opts);
    pmat = repmat(empty_row(), numel(family), 1);
    for k = 1:numel(family)
        c = family(k);
        if c.candidate_name == "none"
            pmat(k) = baseline_row(baseline);
        elseif c.status == "design_only"
            pmat(k) = design_only_row(c);
        else
            pmat(k) = run_candidate(c, baseline, op, rhs, U0, state0, ...
                step_cache, ops, params, opts, restart, tol, maxit);
        end
    end
end

function baseline = run_unpreconditioned(op, rhs, U0, state0, ops, params, ...
        opts, restart, tol, maxit)
    t = tic;
    [d, flag, relres, iter] = gmres(op.apply, rhs, restart, tol, maxit);
    runtime = toc(t);
    baseline = struct();
    baseline.d = d;
    baseline.flag = flag;
    baseline.relres = relres;
    baseline.iterations = iteration_count(iter);
    baseline.linear_residual = norm(BE2_apply_jvp_operator_periodic(op, d) - ...
        rhs, 2);
    baseline.newton_residual = residual_after(U0, d, state0, ops, ...
        params, opts);
    baseline.runtime = runtime;
end

function row = baseline_row(baseline)
    row = empty_row();
    row.candidate_name = "none";
    row.status = "baseline";
    row.gmres_iterations = baseline.iterations;
    row.linear_residual = baseline.linear_residual;
    row.newton_residual_after_correction = baseline.newton_residual;
    row.runtime = baseline.runtime;
    row.setup_time = 0;
    row.apply_time = 0;
    row.success = isfinite(baseline.linear_residual);
    row.reason = "unpreconditioned_GMRES_baseline";
    row.recommendation = "comparison_baseline";
end

function row = design_only_row(c)
    row = empty_row();
    row.candidate_name = c.candidate_name;
    row.status = "design_only";
    row.reason = "candidate_design_recorded_no_apply_this_round";
    row.recommendation = "implement_only_after_coupling_and_projection_audit";
end

function row = run_candidate(c, baseline, op, rhs, U0, state0, step_cache, ...
        ops, params, opts, restart, tol, maxit)
    row = empty_row();
    row.candidate_name = c.candidate_name;
    row.status = "implemented";
    try
        t_setup = tic;
        invfun = make_candidate_apply(c.candidate_name, state0, step_cache, ...
            ops, params, opts);
        row.setup_time = toc(t_setup);
        apply_time = 0;
        apply_count = 0;
        timed_inv = @(z) timed_apply(z);
        Afun = @(z) op.apply(timed_inv(z));
        t = tic;
        [z, flag, relres, iter] = gmres(Afun, rhs, restart, tol, maxit);
        row.runtime = toc(t);
        d = timed_inv(z);
        row.apply_time = apply_time;
        row.apply_count = apply_count;
        row.gmres_iterations = iteration_count(iter);
        row.gmres_flag = flag;
        row.gmres_relres = relres;
        row.linear_residual = norm(BE2_apply_jvp_operator_periodic(op, d) - ...
            rhs, 2);
        row.newton_residual_after_correction = residual_after(U0, d, ...
            state0, ops, params, opts);
        row.success = isfinite(row.linear_residual);
        row.reason = classify_reason(row, baseline);
        row.recommendation = recommendation(row, baseline);
    catch err
        row.status = "failed";
        row.reason = string(err.identifier) + ": " + string(err.message);
        row.recommendation = "reject_current_form";
    end

    function y = timed_apply(z0)
        ta = tic;
        y = invfun(z0);
        apply_time = apply_time + toc(ta);
        apply_count = apply_count + 1;
    end
end

function invfun = make_candidate_apply(name, state0, step_cache, ops, params, opts)
    base = BE2_make_P0_spectral_local_preconditioner(state0, ...
        step_cache, struct(), ops, params, opts);
    switch string(name)
        case "P0_old"
            invfun = @(z) BE2_apply_P0_spectral_local_preconditioner(base, z);
        case "P0s_spectral_only"
            q_scale = qv_scale(params, "q");
            v_scale = qv_scale(params, "v");
            invfun = @(z) apply_scaled_spectral(base, z, ops, q_scale, v_scale);
        case "P0s_diag"
            diagM = local_M_diagonal(step_cache.closure.M);
            invfun = @(z) apply_diag_local(base, z, ops, params, diagM);
        case "P0s_block"
            invfun = @(z) apply_block_local(base, z, ops, params, ...
                step_cache.closure.M);
        case "P2_projection_velocity"
            invfun = @(z) apply_projection_velocity_only(base, z, ops);
        case "P3_additive_spectral_local"
            invfun = @(z) apply_additive_spectral_local(base, z, ops, ...
                params, step_cache.closure.M);
        otherwise
            error('BE2_preconditioner_smoke_matrix_round52:UnsupportedCandidate', ...
                'candidate %s is not implemented.', name);
    end
end

function y = apply_scaled_spectral(base, z, ops, q_scale, v_scale)
    y0 = BE2_apply_P0_spectral_local_preconditioner(base, z);
    [q, v] = BE2_unpack_unknown_qv(y0, ops);
    y = BE2_pack_unknown_qv(q_scale .* q, v_scale .* v);
end

function y = apply_diag_local(base, z, ops, params, diagM)
    y0 = BE2_apply_P0_spectral_local_preconditioner(base, z);
    [q, v] = BE2_unpack_unknown_qv(y0, ops);
    denom = 1 + params.dt .* max(abs(diagM), 1.0e-12);
    q = q ./ denom;
    y = BE2_pack_unknown_qv(q, qv_scale(params, "v") .* v);
end

function y = apply_block_local(base, z, ops, params, M)
    y0 = BE2_apply_P0_spectral_local_preconditioner(base, z);
    [q, v] = BE2_unpack_unknown_qv(y0, ops);
    q = local_block_solve(q, M, params.dt);
    y = BE2_pack_unknown_qv(q, qv_scale(params, "v") .* v);
end

function y = apply_projection_velocity_only(base, z, ops)
    y0 = BE2_apply_P0_spectral_local_preconditioner(base, z);
    [~, v] = BE2_unpack_unknown_qv(y0, ops);
    [rq, ~] = BE2_unpack_unknown_qv(z, ops);
    y = BE2_pack_unknown_qv(rq, v);
end

function y = apply_additive_spectral_local(base, z, ops, params, M)
    y0 = BE2_apply_P0_spectral_local_preconditioner(base, z);
    [q_spectral, v] = BE2_unpack_unknown_qv(y0, ops);
    [rq, ~] = BE2_unpack_unknown_qv(z, ops);
    q_local = local_block_solve(rq, M, params.dt);
    q = 0.5 .* (q_spectral + q_local);
    y = BE2_pack_unknown_qv(q, qv_scale(params, "v") .* v);
end

function q = local_block_solve(rq, M, dt)
    Ny = size(rq, 1);
    Nx = size(rq, 2);
    q = zeros(size(rq));
    eye5 = eye(5);
    for j = 1:Ny
        for i = 1:Nx
            A = eye5 + dt .* squeeze(M(j, i, :, :));
            qloc = A \ squeeze(rq(j, i, :));
            q(j, i, :) = reshape(qloc, 1, 1, 5);
        end
    end
end

function d = local_M_diagonal(M)
    Ny = size(M, 1);
    Nx = size(M, 2);
    d = zeros(Ny, Nx, 5);
    for comp = 1:5
        d(:, :, comp) = M(:, :, comp, comp);
    end
end

function s = qv_scale(params, part)
    switch string(part)
        case "q"
            s = 1 ./ max(1.0e-12, 1 + abs(params.dt * params.c));
        otherwise
            s = 1 ./ max(1.0e-12, abs(params.rho_s) + abs(params.dt * params.eta));
    end
end

function n = residual_after(U0, dU, state0, ops, params, opts)
    R = BE2_residual_coupled_second_order_periodic(U0 + dU, ...
        state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, ops, params, opts);
    n = norm(R(:), 2);
end

function reason = classify_reason(row, baseline)
    if ~row.success
        reason = "residual_not_finite";
    elseif row.linear_residual > max(1.0e-8, 100 * max(baseline.linear_residual, eps))
        reason = "linear_residual_degraded";
    elseif row.gmres_iterations < baseline.iterations
        reason = "iterations_reduced";
    elseif row.gmres_iterations > baseline.iterations
        reason = "iterations_increased";
    else
        reason = "iteration_count_unchanged";
    end
end

function rec = recommendation(row, baseline)
    if ~row.success || row.linear_residual > max(1.0e-8, ...
            100 * max(baseline.linear_residual, eps))
        rec = "reject_current_form";
    elseif row.gmres_iterations < baseline.iterations && ...
            row.runtime <= baseline.runtime
        rec = "promising";
    elseif row.gmres_iterations < baseline.iterations
        rec = "mathematically_promising_implementation_costly";
    elseif row.gmres_iterations > baseline.iterations
        rec = "reject_or_redesign";
    else
        rec = "inconclusive";
    end
end

function row = empty_row()
    row = struct();
    row.candidate_name = "";
    row.status = "unresolved";
    row.gmres_iterations = NaN;
    row.gmres_flag = NaN;
    row.gmres_relres = NaN;
    row.linear_residual = NaN;
    row.newton_residual_after_correction = NaN;
    row.runtime = NaN;
    row.setup_time = NaN;
    row.apply_time = NaN;
    row.apply_count = NaN;
    row.success = false;
    row.reason = "";
    row.recommendation = "";
    row.exact_jvp_unchanged = true;
    row.preconditioner_replaces_jvp = false;
    row.pressure_diagnostic_only = true;
    row.production_validated = false;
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
