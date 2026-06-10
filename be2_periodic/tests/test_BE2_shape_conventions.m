function diag = test_BE2_shape_conventions()
%TEST_BE2_SHAPE_CONVENTIONS Lock periodic field and packed-vector shapes.
    Nx = 7;
    Ny = 5;
    ops = BE2_periodic_operators(Nx, Ny, 2*pi, 3*pi);

    assert_size(ops.x, [1, Nx], 'ops.x');
    assert_size(ops.y, [1, Ny], 'ops.y');
    assert_size(ops.KX, [Ny, Nx], 'ops.KX');
    assert_size(ops.KY, [Ny, Nx], 'ops.KY');
    assert_size(ops.X, [Ny, Nx], 'ops.X');
    assert_size(ops.Y, [Ny, Nx], 'ops.Y');

    q = zeros(Ny, Nx, 5);
    for comp = 1:5
        q(:, :, comp) = comp + ops.X + 10 * ops.Y;
    end
    qvec = BE2_pack_qfield(q);
    q_back = BE2_unpack_qfield(qvec, ops);
    q_roundtrip = norm(q_back(:) - q(:), inf);
    assert_below(q_roundtrip, 0, 'q pack/unpack');

    v = zeros(Ny, Nx, 3);
    for comp = 1:3
        v(:, :, comp) = -comp + 2 * ops.X - ops.Y;
    end
    state = BE2_pack_state(q, v);
    [q_full_back, v_back] = BE2_unpack_state(state, ops);
    q_full_error = norm(q_full_back(:) - q(:), inf);
    v_roundtrip = norm(v_back(:) - v(:), inf);
    assert_below(q_full_error, 0, 'full-state q unpack');
    assert_below(v_roundtrip, 0, 'v pack/unpack');

    scalar = sin(ops.X) .* cos(ops.Y);
    [sx, sy, slap] = BE2_periodic_derivatives(scalar, ops);
    assert_size(sx, [Ny, Nx], 'scalar dx');
    assert_size(sy, [Ny, Nx], 'scalar dy');
    assert_size(slap, [Ny, Nx], 'scalar lap');

    [qx, qy, qlap] = BE2_periodic_derivatives(q, ops);
    assert_size(qx, [Ny, Nx, 5], 'q dx');
    assert_size(qy, [Ny, Nx, 5], 'q dy');
    assert_size(qlap, [Ny, Nx, 5], 'q lap');

    diag = struct();
    diag.Nx = Nx;
    diag.Ny = Ny;
    diag.q_roundtrip_inf = q_roundtrip;
    diag.full_state_q_roundtrip_inf = q_full_error;
    diag.v_roundtrip_inf = v_roundtrip;
    diag.qvec_length = numel(qvec);
    diag.state_length = numel(state);
end

function assert_size(value, expected, name)
    actual = size(value);
    if numel(actual) > numel(expected)
        actual = actual(1:numel(expected));
    end
    if ~isequal(actual, expected)
        error('test_BE2_shape_conventions:SizeFailed', ...
            '%s size is %s, expected %s.', name, mat2str(size(value)), mat2str(expected));
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_shape_conventions:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
