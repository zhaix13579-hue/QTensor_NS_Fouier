function meta = BE_assert_initial_state_legendre(qv, p, ops, bc, meta)
%BE_ASSERT_INITIAL_STATE_LEGENDRE  Validate initial state and append diagnostics.
    if nargin < 5 || isempty(meta)
        meta = struct();
    end

    assert(numel(qv) == 8 * ops.n * ops.n, 'Initial state has wrong length.');
    assert(numel(p) == ops.n * ops.n, 'Initial pressure has wrong length.');
    assert(all(isfinite(qv)), 'Initial state contains NaN/Inf.');
    assert(all(isfinite(p)), 'Initial pressure contains NaN/Inf.');

    bc_state = BE_dirichlet_state(ops, bc, 0);
    boundary_rows = BE_state_boundary_indices(ops, 1:8);
    boundary_error = norm(qv(boundary_rows) - bc_state(boundary_rows), inf);
    admissible = Quasi_entropy2_Flag(qv, ops.n) == 1;

    assert(boundary_error < 1e-12, 'Initial state boundary error is %.3e.', boundary_error);
    assert(admissible, 'Initial Q violates admissibility.');

    [lambda_min, lambda_max] = BE_q_eigenvalue_range(qv, ops.n);
    [~, div_stats] = BE_velocity_divergence_legendre(qv, ops);

    meta.boundary_error = boundary_error;
    meta.admissible = admissible;
    meta.lambda_min_Q = lambda_min;
    meta.lambda_max_Q = lambda_max;
    meta.divergence = div_stats;
end
