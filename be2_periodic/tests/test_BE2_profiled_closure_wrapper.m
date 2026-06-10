function diag = test_BE2_profiled_closure_wrapper()
%TEST_BE2_PROFILED_CLOSURE_WRAPPER Closure wrapper smoke.
    Ny = 2;
    Nx = 2;
    qbar = admissible_qbar(Ny, Nx);
    params = BE2_default_params();
    prof = BE2_periodic_profile_context(struct('profile_runtime', true, ...
        'profile_fine_grained', true));
    opts = BE2_default_options(struct('epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'profile_runtime', true, ...
        'profile_fine_grained', true, 'profile_id', prof.profile_id, ...
        'profile_context_initialized', true));
    base = BE2_closure_from_qbar_periodic(qbar, params, ...
        BE2_default_options(struct('epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true)));
    closure_fun = @() BE2_closure_from_qbar_periodic(qbar, params, opts);
    wrapped = BE2_profiled_closure_wrapper(closure_fun, prof, opts);
    profiled = wrapped();
    snap = BE2_periodic_profile_accumulator(prof, 'snapshot');
    err = norm(base.M(:) - profiled.M(:), inf);
    if err ~= 0 || snap.closure_total_time <= 0 || ...
            snap.closure_pointwise_call_count < Ny * Nx || ...
            snap.closure_block_assembly_time <= 0
        error('test_BE2_profiled_closure_wrapper:Failed', ...
            'closure wrapper changed output or missed timing.');
    end

    diag = struct();
    diag.closure_error_inf = err;
    diag.closure_total_time = snap.closure_total_time;
    diag.closure_pointwise_call_count = snap.closure_pointwise_call_count;
    diag.closure_block_assembly_time = snap.closure_block_assembly_time;
end

function q = admissible_qbar(Ny, Nx)
    [X, Y] = meshgrid((0:Nx-1) * 2*pi / Nx, (0:Ny-1) * 2*pi / Ny);
    q = zeros(Ny, Nx, 5);
    q(:, :, 1) = 0.030 + 0.004 * sin(X);
    q(:, :, 2) = 0.012 + 0.003 * cos(Y);
    q(:, :, 3) = 0.006 * sin(X + Y);
    q(:, :, 4) = 0.005 * cos(X - Y);
    q(:, :, 5) = 0.004 * sin(2 * X - Y);
end
