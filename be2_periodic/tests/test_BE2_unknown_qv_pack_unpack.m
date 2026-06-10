function diag = test_BE2_unknown_qv_pack_unpack()
%TEST_BE2_UNKNOWN_QV_PACK_UNPACK Check coupled unknown vector ordering.
    ops = BE2_periodic_operators(4, 3, 2*pi, 2*pi);
    N = ops.Nx * ops.Ny;

    q = zeros(ops.Ny, ops.Nx, 5);
    v = zeros(ops.Ny, ops.Nx, 3);
    for comp = 1:5
        q(:, :, comp) = reshape(100 * comp + (1:N), ops.Ny, ops.Nx);
    end
    for comp = 1:3
        v(:, :, comp) = reshape(1000 * comp + (1:N), ops.Ny, ops.Nx);
    end

    Uvec = BE2_pack_unknown_qv(q, v);
    [q2, v2] = BE2_unpack_unknown_qv(Uvec, ops);

    q_error = norm(q2(:) - q(:), inf);
    v_error = norm(v2(:) - v(:), inf);
    length_error = abs(numel(Uvec) - 8 * N);

    assert_below(q_error, 0, 'q roundtrip');
    assert_below(v_error, 0, 'v roundtrip');
    assert_below(length_error, 0, 'packed length');

    order_error = 0;
    for comp = 1:5
        page = q(:, :, comp);
        order_error = max(order_error, norm(Uvec(comp:8:end) - page(:), inf));
    end
    for comp = 1:3
        page = v(:, :, comp);
        order_error = max(order_error, norm(Uvec(5 + comp:8:end) - page(:), inf));
    end
    assert_below(order_error, 0, 'component order');

    diag = struct();
    diag.q_roundtrip_inf = q_error;
    diag.v_roundtrip_inf = v_error;
    diag.vector_length = numel(Uvec);
    diag.component_order_inf = order_error;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_unknown_qv_pack_unpack:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
