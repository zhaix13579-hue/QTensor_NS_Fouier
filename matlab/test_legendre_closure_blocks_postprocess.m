function test_legendre_closure_blocks_postprocess()
%TEST_LEGENDRE_CLOSURE_BLOCKS_POSTPROCESS  Save blocks now, eigs later.
    addpath(fileparts(mfilename('fullpath')));

    outdir = tempname;
    cleanup = onCleanup(@() cleanup_dir(outdir));

    params = struct('n', 4, 'Length', 2, 'time', 1e-4, 'ntime', 1, ...
        'nmax', 1, 'bc_kind', 'smooth_demo', 'initial_profile', 'smooth');
    run_opts = BE_default_run_options_legendre();
    run_opts.step_output_dir = outdir;
    run_opts.save_step_files = true;
    run_opts.save_step_stride = 1;
    run_opts.save_latest_every_step = true;
    run_opts.save_diagnostics_mat = false;
    run_opts.save_diagnostics_csv = false;
    run_opts.print_stride = 0;
    run_opts.enable_steady_stop = false;
    run_opts.compute_closure_eigs = false;
    run_opts.save_closure_blocks = true;
    solver_opts = struct('newton_rel_tol', 1e-7, 'newton_abs_tol', 1e-9, ...
        'gmres_tol', 1e-7, 'use_parallel_closure', false);

    diagnostics = run_dirichlet_legendre_case(params, run_opts, solver_opts, struct('seed', 1));
    assert(isnan(diagnostics.Max_M_eig(1)));

    [~, ~, ~, step, ~, diag] = BE_stepfile_read_frame(outdir, 1);
    assert(step == 1);
    assert(isfield(diag, 'M_blocks'));
    assert(isfield(diag, 'M_inv_blocks'));
    assert(isfield(diag, 'solver_info'));
    assert(~isfield(diag.solver_info, 'closure_blocks'));

    stats = BE_closure_block_eigs_legendre(diag.M_blocks, diag.M_inv_blocks);
    assert(all(isfinite(stats.M_eig(:))));
    assert(all(isfinite(stats.M_inv_eig(:))));
    assert(isfinite(stats.Max_M_eig));
    assert(isfinite(stats.Min_M_inv_eig));

    fprintf('Closure block postprocess test passed.\n');
end

function cleanup_dir(outdir)
    if exist(outdir, 'dir') == 7
        rmdir(outdir, 's');
    end
end
