function test_legendre_pressure_projection_cache()
%TEST_LEGENDRE_PRESSURE_PROJECTION_CACHE  Cached projection is deterministic.
    addpath(fileparts(mfilename('fullpath')));

    ops = BE_legendre_operators(6, 2);
    bc = BE_default_dirichlet_bc('smooth_demo');
    [q, p] = initial_BE_dirichlet_legendre(ops, bc, 'smooth', struct('seed', 5));
    bc_state = BE_dirichlet_state(ops, bc, 0);

    q(6:8:end) = q(6:8:end) + 0.01 * sin((1:ops.n * ops.n).');
    q(7:8:end) = q(7:8:end) + 0.01 * cos((1:ops.n * ops.n).');
    q = BE_apply_dirichlet_state(q, bc_state, ops, 6:8);

    clear BE_pressure_project_legendre
    [q1, p1, info1] = BE_pressure_project_legendre(q, p, ops, 1e-4, 1, bc_state);
    [q2, p2, info2] = BE_pressure_project_legendre(q, p, ops, 1e-4, 1, bc_state);

    assert(norm(q1 - q2, inf) < 1e-12);
    assert(norm(p1 - p2, inf) < 1e-12);
    assert(abs(info1.after.max_interior - info2.after.max_interior) < 1e-12);

    fprintf('Pressure projection cache test passed.\n');
end
