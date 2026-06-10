function test_legendre_energy_monotone()
    % Short regression check for energy decay with stationary Dirichlet data.

    c02 = 13.111739244;
    c21 = 1.6e-3;
    c22 = 2.0e-3;
    c24 = 1.5e-3;
    rhos = 1;
    eta = 1;

    n = 4;
    Length = 2;
    dt = 1e-4;
    steps = 5;

    ops = BE_legendre_operators(n, Length);
    bc = BE_default_dirichlet_bc('stationary');
    [q, p] = initial_BE_dirichlet_legendre(ops, bc, 'stable');
    a0 = cell(n, n);

    energy = zeros(steps + 1, 1);

    for j = 1:steps + 1
        [qx, qy] = state_first_derivatives(q, ops);
        energy(j) = TotalEnergy_legendre(q, qx, qy, ops, c02, c21, c22, c24, rhos);

        if j <= steps
            [~, mesh_eigenvalue, mesh_eigenvector] = Eigenvector(q, n);
            [q, p, ~, ~, a0] = Qtensor_flow2D_step_legendre( ...
                q, p, mesh_eigenvalue, mesh_eigenvector, ops, bc, 20, dt, ...
                c02, c21, c22, c24, a0, j, rhos, eta);
        end
    end

    increments = diff(energy);
    fprintf('Legendre stationary Dirichlet energy sequence:\n');
    disp([energy, [NaN; increments]]);
    fprintf('max energy increment = %.16e\n', max(increments));

    assert(max(increments) <= 1e-10);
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
