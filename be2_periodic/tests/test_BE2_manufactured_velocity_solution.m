function diag = test_BE2_manufactured_velocity_solution()
%TEST_BE2_MANUFACTURED_VELOCITY_SOLUTION Exact periodic manufactured fields.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    params = BE2_default_params();
    opts = BE2_default_options();
    sol = BE2_manufactured_velocity_solution(0.37, ops, params, opts);

    if ~isequal(size(sol.v), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(sol.p), [ops.Ny, ops.Nx]) || ...
            ~isequal(size(sol.gradp), [ops.Ny, ops.Nx, 3])
        error('test_BE2_manufactured_velocity_solution:BadShape', ...
            'manufactured v/p/gradp shapes are wrong.');
    end
    vals = [sol.v(:); sol.p(:); sol.gradp(:); sol.div_v(:)];
    if any(~isfinite(vals))
        error('test_BE2_manufactured_velocity_solution:NonFinite', ...
            'manufactured fields must be finite.');
    end
    grad_error = norm(sol.gradp(:) - sol.gradp_spectral(:), inf);
    if sol.div_v_l2 > 1.0e-12 || abs(sol.pressure_mean) > 1.0e-12 || ...
            grad_error > 1.0e-12
        error('test_BE2_manufactured_velocity_solution:BadExactField', ...
            'manufactured field is not divergence-free, zero-mean, or gradient-consistent.');
    end
    if norm(sol.v(:, :, 3), 'fro') <= 0
        error('test_BE2_manufactured_velocity_solution:ZeroV3', ...
            'manufactured v3 should be nonzero.');
    end

    diag = struct();
    diag.div_v_l2 = sol.div_v_l2;
    diag.pressure_mean = sol.pressure_mean;
    diag.gradp_spectral_inf_error = grad_error;
    diag.v_norm = norm(sol.v(:), 2);
    diag.p_norm = norm(sol.p(:), 2);
end
