function diag = test_BE2_closure_solve_from_q_parfor_strict()
%TEST_BE2_CLOSURE_SOLVE_FROM_Q_PARFOR_STRICT Round 51 strict closure smoke.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4));
    ops = BE2_periodic_operators(4, 4, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    qbar = BE2_compute_qbar(state0.q_cur, state0.q_prev, opts);

    serial_opts = opts;
    serial_opts.use_closure_parfor = false;
    [s, sinfo] = BE2_closure_solve_from_q_parfor_strict(qbar, serial_opts);
    par_opts = opts;
    par_opts.use_closure_parfor = true;
    par_opts.closure_parallel_backend = "parfor";
    par_opts.closure_parfor_start_pool_if_missing = false;
    [p, pinfo] = BE2_closure_solve_from_q_parfor_strict(qbar, par_opts);

    rel = max([rel_l2(s.M, p.M), rel_l2(s.M_inv, p.M_inv), ...
        rel_l2(s.N, p.N), rel_l2(s.M4, p.M4)]);
    legal = ["parfor_backend_completed", "parallel_pool_available", ...
        "parallel_pool_available_worker_count_mismatch", ...
        "parallel_pool_unavailable", "parallel_toolbox_unavailable"];
    if rel > 1.0e-12 || sinfo.closure_failure_count ~= ...
            pinfo.closure_failure_count || ~any(pinfo.reason == legal)
        error('test_BE2_closure_solve_from_q_parfor_strict:Failed', ...
            'strict closure parfor equivalence smoke failed.');
    end
    if ~isfield(p, 'm4P') || ~isfield(p, 'B') || ~isfield(p, 'Q4')
        error('test_BE2_closure_solve_from_q_parfor_strict:MissingAlias', ...
            'strict closure output must expose m4P/B/Q4 aliases.');
    end

    diag = struct('rel_error', rel, 'backend_used', pinfo.backend_used, ...
        'reason', pinfo.reason, 'worker_count', pinfo.worker_count);
end

function value = rel_l2(a, b)
    value = norm(a(:) - b(:), 2) ./ max(1, norm(a(:), 2));
end
