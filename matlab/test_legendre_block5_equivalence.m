function test_legendre_block5_equivalence()
    % Check that structured 5-by-5 block operators match sparse block matrices.

    c02 = 13.111739244;
    c21 = 1.6e-3;
    c22 = 2.0e-3;
    c24 = 1.5e-3;
    rhos = 1;
    eta = 1;
    dt = 1e-4;

    ops = BE_legendre_operators(4, 2);
    bc = BE_default_dirichlet_bc();
    [q, p] = initial_BE_dirichlet_legendre(ops, bc, 'stable');
    [~, mesh_eigenvalue, mesh_eigenvector] = Eigenvector(q, ops.n);

    [M_block, M_sparse, m4P_block, m4P_sparse, Q4_block, Q4_sparse] = build_test_closures( ...
        mesh_eigenvalue, mesh_eigenvector, cell(ops.n, ops.n), 1, ops.n);

    rng(1);
    w = randn(size(q)) * 1e-3;
    boundary_rows = BE_state_boundary_indices(ops, 1:8);

    br_block = b_right_vec_legendre(q, p, ops, M_block, c02, c24, dt, m4P_block, rhos);
    br_sparse = b_right_vec_legendre(q, p, ops, M_sparse, c02, c24, dt, m4P_sparse, rhos);

    bl_block = b_left_vec_legendre(q, q, ops, c21, c22, c24, dt, M_block, m4P_block, Q4_block, rhos, eta);
    bl_sparse = b_left_vec_legendre(q, q, ops, c21, c22, c24, dt, M_sparse, m4P_sparse, Q4_sparse, rhos, eta);

    j_block = Jacobi_G_legendre(w, q, q, ops, c21, c22, c24, rhos, M_block, m4P_block, Q4_block, dt, eta, boundary_rows);
    j_sparse = Jacobi_G_legendre(w, q, q, ops, c21, c22, c24, rhos, M_sparse, m4P_sparse, Q4_sparse, dt, eta, boundary_rows);

    fprintf('b_right block/sparse error = %.16e\n', norm(br_block - br_sparse, inf));
    fprintf('b_left  block/sparse error = %.16e\n', norm(bl_block - bl_sparse, inf));
    fprintf('Jacobi  block/sparse error = %.16e\n', norm(j_block - j_sparse, inf));

    assert(norm(br_block - br_sparse, inf) < 1e-12);
    assert(norm(bl_block - bl_sparse, inf) < 1e-12);
    assert(norm(j_block - j_sparse, inf) < 1e-10);
end

function [M_block, M_sparse, m4P_block, m4P_sparse, Q4_block, Q4_sparse] = build_test_closures( ...
        mesh_eigenvalues, mesh_eigenvector, a_i, iter_time, n)
    N = n * n;
    M_vals = zeros(25, N);
    m4P_vals = zeros(25, N);
    Q4_vals = zeros(25, N);

    for k = 1:N
        [M_temp, ~, m4P_temp, Q4_temp] = M4tensor_Q( ...
            mesh_eigenvalues{k}, mesh_eigenvector{k}, a_i{k}, iter_time);
        M_vals(:, k) = M_temp(:);
        m4P_vals(:, k) = m4P_temp(:);
        Q4_vals(:, k) = Q4_temp(:);
    end

    M_block = BE_block5_create(M_vals, n, 'M_test');
    m4P_block = BE_block5_create(m4P_vals, n, 'm4P_test');
    Q4_block = BE_block5_create(Q4_vals, n, 'Q4_test');

    M_sparse = block_values_to_sparse(M_vals, n);
    m4P_sparse = block_values_to_sparse(m4P_vals, n);
    Q4_sparse = block_values_to_sparse(Q4_vals, n);
end

function S = block_values_to_sparse(vals, n)
    N = n * n;
    [block_rows, block_cols] = ndgrid(1:5, 1:5);
    offsets = 5 * (0:N - 1);
    rows = block_rows(:) + offsets;
    cols = block_cols(:) + offsets;
    S = sparse(rows(:), cols(:), vals(:), 5 * N, 5 * N);
end
