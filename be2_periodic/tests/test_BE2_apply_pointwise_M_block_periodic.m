function diag = test_BE2_apply_pointwise_M_block_periodic()
%TEST_BE2_APPLY_POINTWISE_M_BLOCK_PERIODIC Round 52 M block apply tests.
    Nx = 3;
    Ny = 2;
    M = deterministic_blocks(Ny, Nx);
    w = deterministic_field(Ny, Nx);
    y = BE2_apply_pointwise_M_block_periodic(M, w);
    y_loop = BE2_apply_pointwise_M_block_periodic(M, w, ...
        struct('pointwise_apply_mode', "loop"));
    y_sparse = explicit_sparse_apply(M, w);
    rel = norm(y(:) - y_sparse(:), 2) ./ max(1, norm(y_sparse(:), 2));
    rel_loop = norm(y(:) - y_loop(:), 2) ./ max(1, norm(y(:), 2));
    y_vec = BE2_apply_pointwise_M_block_periodic(M, BE2_pack_qfield(w));
    y_vec_field = BE2_unpack_qfield(y_vec, Nx, Ny);
    rel_vec = norm(y(:) - y_vec_field(:), 2) ./ max(1, norm(y(:), 2));
    rejected = catches_bad_size(M);
    if rel > 1.0e-14 || rel_loop > 1.0e-14 || rel_vec > 1.0e-14 || ~rejected
        error('test_BE2_apply_pointwise_M_block_periodic:Failed', ...
            'pointwise M block apply failed.');
    end
    diag = struct('rel_error_sparse_compare', rel, ...
        'rel_error_loop_compare', rel_loop, ...
        'rel_error_packed_compare', rel_vec, ...
        'uses_global_sparse_in_production_path', false, ...
        'bad_size_rejected', rejected);
end

function M = deterministic_blocks(Ny, Nx)
    M = zeros(Ny, Nx, 5, 5);
    for j = 1:Ny
        for i = 1:Nx
            A = reshape(sin(0.1 * (1:25) + i + 2 * j), 5, 5);
            M(j, i, :, :) = A + 6 * eye(5);
        end
    end
end

function w = deterministic_field(Ny, Nx)
    idx = reshape(1:(5 * Nx * Ny), Ny, Nx, 5);
    w = sin(0.3 .* idx) + 0.1 .* cos(0.2 .* idx);
end

function y = explicit_sparse_apply(M, w)
    Ny = size(M, 1);
    Nx = size(M, 2);
    N = Nx * Ny;
    A = sparse(5 * N, 5 * N);
    for p = 1:N
        [j, i] = ind2sub([Ny, Nx], p);
        rows = (5 * (p - 1) + 1):(5 * p);
        A(rows, rows) = squeeze(M(j, i, :, :));
    end
    y = BE2_unpack_qfield(A * BE2_pack_qfield(w), Nx, Ny);
end

function ok = catches_bad_size(M)
    ok = false;
    try
        BE2_apply_pointwise_M_block_periodic(M, zeros(2, 3, 4));
    catch
        ok = true;
    end
end
