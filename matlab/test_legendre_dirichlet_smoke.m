function test_legendre_dirichlet_smoke()
    % Quick smoke test for the Dirichlet-Legendre code path.

    c02 = 13.111739244;
    c21 = 1.6e-3;
    c22 = 2.0e-3;
    c24 = 1.5e-3;
    rhos = 1;
    eta = 1;

    ops = BE_legendre_operators(4, 2);
    bc = BE_default_dirichlet_bc();

    [q, p] = initial_BE_dirichlet_legendre(ops, bc, 'stable');
    assert(Quasi_entropy2_Flag(q, ops.n) == 1);

    [qx, qy] = state_first_derivatives(q, ops);
    energy0 = TotalEnergy_legendre(q, qx, qy, ops, c02, c21, c22, c24, rhos);

    [~, mesh_eigenvalue, mesh_eigenvector] = Eigenvector(q, ops.n);
    [q_new, ~, newton_iter, gmres_iter] = Qtensor_flow2D_step_legendre( ...
        q, p, mesh_eigenvalue, mesh_eigenvector, ops, bc, 1, 1e-4, ...
        c02, c21, c22, c24, cell(ops.n, ops.n), 1, rhos, eta);

    rows = BE_state_boundary_indices(ops, 1:8);
    bc_state = BE_dirichlet_state(ops, bc, 1e-4);
    boundary_error = norm(q_new(rows) - bc_state(rows), inf);

    fprintf('Dirichlet-Legendre smoke test passed.\n');
    fprintf('energy0        = %.16e\n', energy0);
    fprintf('newton_iter    = %d\n', newton_iter);
    fprintf('gmres_iter     = %d\n', gmres_iter);
    fprintf('boundary_error = %.16e\n', boundary_error);
end

function [qv_x, qv_y] = state_first_derivatives(qv, ops)
    n = ops.n;
    F = zeros(n, n, 8);

    for comp = 1:8
        F(:, :, comp) = reshape(qv(comp:8:end), n, n);
    end

    [Fx, Fy] = BE_legendre_derivatives(F, ops);

    qv_x = zeros(size(qv));
    qv_y = zeros(size(qv));
    Fxv = reshape(Fx, [], 8);
    Fyv = reshape(Fy, [], 8);

    for comp = 1:8
        qv_x(comp:8:end) = Fxv(:, comp);
        qv_y(comp:8:end) = Fyv(:, comp);
    end
end
