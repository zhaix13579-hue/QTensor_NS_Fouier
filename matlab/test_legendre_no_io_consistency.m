function test_legendre_no_io_consistency()
%TEST_LEGENDRE_NO_IO_CONSISTENCY  关闭 I/O 不应改变数值结果。
    addpath(fileparts(mfilename('fullpath')));

    outdir = tempname;
    cleanup = onCleanup(@() cleanup_dir(outdir));

    params = struct('n', 4, 'Length', 2, 'time', 1e-4, 'ntime', 2, ...
        'nmax', 2, 'bc_kind', 'smooth_demo', 'initial_profile', 'smooth');
    solver_opts = struct('newton_rel_tol', 1e-7, 'newton_abs_tol', 1e-9, ...
        'gmres_tol', 1e-7, 'use_parallel_closure', false, ...
        'auto_start_parallel_pool', false);
    init_opts = struct('seed', 11);

    with_io = BE_default_run_options_legendre();
    with_io.step_output_dir = outdir;
    with_io.save_step_files = true;
    with_io.save_step_stride = 100;
    with_io.save_latest_every_step = true;
    with_io.latest_save_mode = 'state_only';
    with_io.save_closure_blocks = false;
    with_io.save_diagnostics_mat = false;
    with_io.save_diagnostics_csv = false;
    with_io.print_stride = 0;
    with_io.enable_steady_stop = false;
    with_io.energy_stride = 0;
    with_io.eigen_diagnostic_stride = 0;

    no_io = with_io;
    no_io.save_step_files = false;
    no_io.save_diagnostics_mat = false;
    no_io.save_diagnostics_csv = false;

    d_io = run_dirichlet_legendre_case(params, with_io, solver_opts, init_opts);
    d_no_io = run_dirichlet_legendre_case(params, no_io, solver_opts, init_opts);

    rel_l2 = norm(d_io.final_state - d_no_io.final_state, 2) ...
        / max(1, norm(d_io.final_state, 2));
    max_abs = norm(d_io.final_state - d_no_io.final_state, inf);
    p_rel_l2 = norm(d_io.final_pressure - d_no_io.final_pressure, 2) ...
        / max(1, norm(d_io.final_pressure, 2));

    assert(rel_l2 < 1e-13);
    assert(max_abs < 1e-13);
    assert(p_rel_l2 < 1e-13);

    fprintf('No-I/O consistency test passed: rel_l2=%.3e, max_abs=%.3e, p_rel_l2=%.3e.\n', ...
        rel_l2, max_abs, p_rel_l2);
end

function cleanup_dir(outdir)
    if exist(outdir, 'dir') == 7
        rmdir(outdir, 's');
    end
end
