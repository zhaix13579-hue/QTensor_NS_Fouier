function test_legendre_steady_stop()
%TEST_LEGENDRE_STEADY_STOP  Unit and short-run tests for steady stopping.
    addpath(fileparts(mfilename('fullpath')));

    qold = [1; 2; 2];
    qnew = [1; 2; 3];
    expected_q_rel = 1 / max(1, norm(qold));
    assert(abs(relative_state_change_legendre(qnew, qold) - expected_q_rel) < 10 * eps);
    assert(abs(relative_energy_change_legendre(11, 10) - 0.1) < 10 * eps);

    run_opts = BE_default_run_options_legendre();
    run_opts.steady_q_rel_tol = 1;
    run_opts.steady_energy_rel_tol = 1;
    run_opts.steady_min_steps = 3;
    run_opts.steady_patience = 2;

    counter = 0;
    [counter, stop] = update_steady_stop_legendre(1, 0, 0, run_opts, counter);
    assert(counter == 0 && ~stop);
    [counter, stop] = update_steady_stop_legendre(2, 0, 0, run_opts, counter);
    assert(counter == 0 && ~stop);
    [counter, stop] = update_steady_stop_legendre(3, 0, 0, run_opts, counter);
    assert(counter == 1 && ~stop);
    [counter, stop] = update_steady_stop_legendre(4, 0, 0, run_opts, counter);
    assert(counter == 2 && stop);

    run_opts.steady_use_energy = false;
    counter = 0;
    [counter, stop] = update_steady_stop_legendre(3, 0, NaN, run_opts, counter);
    assert(counter == 1 && ~stop);
    [counter, stop] = update_steady_stop_legendre(4, 0, NaN, run_opts, counter);
    assert(counter == 2 && stop);

    run_opts.steady_use_energy = true;
    counter = 1;
    [counter, stop] = update_steady_stop_legendre(5, 0, NaN, run_opts, counter);
    assert(counter == 1 && ~stop);

    params = struct('n', 4, 'Length', 2, 'time', 1e-3, 'ntime', 3, ...
        'nmax', 2, 'bc_kind', 'smooth_demo', 'initial_profile', 'smooth');
    solver_opts = struct('newton_rel_tol', 1e-7, 'newton_abs_tol', 1e-9, ...
        'gmres_tol', 1e-7, 'compute_closure_eigs', false, ...
        'use_parallel_closure', false);
    init_opts = struct('seed', 7);

    run_opts = BE_default_run_options_legendre();
    run_opts.save_step_files = false;
    run_opts.save_diagnostics_csv = false;
    run_opts.save_diagnostics_mat = false;
    run_opts.print_stride = 0;
    run_opts.compute_closure_eigs = false;
    run_opts.steady_min_steps = 1;
    run_opts.steady_patience = 1;
    run_opts.steady_q_rel_tol = 1;
    run_opts.steady_energy_rel_tol = 1;
    d = run_dirichlet_legendre_case(params, run_opts, solver_opts, init_opts);
    assert(d.completed_step == 1);
    assert(d.final_stop_reason == "steady_state");

    run_opts.enable_steady_stop = false;
    d = run_dirichlet_legendre_case(params, run_opts, solver_opts, init_opts);
    assert(d.completed_step == params.ntime);
    assert(d.final_stop_reason == "completed_requested_steps");

    run_opts.enable_steady_stop = false;
    run_opts.stop_step = 2;
    d = run_dirichlet_legendre_case(params, run_opts, solver_opts, init_opts);
    assert(d.completed_step == 2);
    assert(d.final_stop_reason == "stop_step");

    fprintf('Legendre steady-stop tests passed.\n');
end
