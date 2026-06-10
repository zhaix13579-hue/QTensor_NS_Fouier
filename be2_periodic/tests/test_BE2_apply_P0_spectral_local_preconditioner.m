function diag = test_BE2_apply_P0_spectral_local_preconditioner()
%TEST_BE2_APPLY_P0_SPECTRAL_LOCAL_PRECONDITIONER Apply smoke.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4));
    ops = BE2_periodic_operators(4, 4, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    prec = BE2_make_P0_spectral_local_preconditioner(struct(), ...
        struct(), struct(), ops, params, opts);
    r = cos((1:(8 * ops.Nx * ops.Ny)).');
    y = BE2_apply_P0_spectral_local_preconditioner(prec, r);
    bad_failed = false;
    try
        BE2_apply_P0_spectral_local_preconditioner(prec, r(1:end-1));
    catch
        bad_failed = true;
    end
    if numel(y) ~= numel(r) || any(~isfinite(y)) || ~bad_failed
        error('test_BE2_apply_P0_spectral_local_preconditioner:Failed', ...
            'P0 apply failed.');
    end
    diag = struct('output_length', numel(y), ...
        'bad_dimension_rejected', bad_failed, 'output_norm', norm(y));
end
