function diag = test_BE2_closure_solve_from_q_parfor_prototype()
%TEST_BE2_CLOSURE_SOLVE_FROM_Q_PARFOR_PROTOTYPE Closure backend smoke.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4));
    ops = BE2_periodic_operators(4, 4, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    qbar = BE2_compute_qbar(state0.q_cur, state0.q_prev, opts);

    serial_opts = opts;
    serial_opts.use_closure_parfor = false;
    serial_opts.closure_parallel_backend = "serial";
    [closure, info] = BE2_closure_solve_from_q_parfor_prototype(qbar, ...
        serial_opts);
    if info.backend_used ~= "serial" || info.num_failed ~= 0 || ...
            any(~isfinite(closure.M(:))) || any(~isfinite(closure.M_inv(:)))
        error('test_BE2_closure_solve_from_q_parfor_prototype:SerialFailed', ...
            'serial backend did not produce finite closure blocks.');
    end

    par_opts = opts;
    par_opts.use_closure_parfor = true;
    par_opts.closure_parallel_backend = "parfor";
    [closure2, info2] = BE2_closure_solve_from_q_parfor_prototype(qbar, ...
        par_opts);
    legal = ["parfor_backend_completed", "parallel_toolbox_unavailable", ...
        "parallel_pool_unavailable"];
    if ~any(string(info2.reason) == legal) || ...
            any(~isfinite(closure2.M(:)))
        error('test_BE2_closure_solve_from_q_parfor_prototype:BackendFailed', ...
            'parfor-requested backend did not report a legal status.');
    end

    diag = struct('serial_backend', info.backend_used, ...
        'requested_backend_reason', info2.reason, ...
        'requested_worker_count', info2.worker_count);
end
