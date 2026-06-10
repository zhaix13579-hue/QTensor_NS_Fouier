function diag = test_BE2_pack_unpack_unknown_qv_buffered()
%TEST_BE2_PACK_UNPACK_UNKNOWN_QV_BUFFERED Round 47 buffered pack/unpack.
    ops = BE2_periodic_operators(4, 3, 2*pi, 2*pi);
    q = reshape(linspace(-0.01, 0.01, ops.Ny * ops.Nx * 5), ...
        ops.Ny, ops.Nx, 5);
    v = reshape(linspace(-0.02, 0.02, ops.Ny * ops.Nx * 3), ...
        ops.Ny, ops.Nx, 3);
    buffer = struct('unknown', zeros(8 * ops.Nx * ops.Ny, 1), ...
        'q', zeros(ops.Ny, ops.Nx, 5), 'v', zeros(ops.Ny, ops.Nx, 3));
    opts = BE2_default_options(struct('use_shape_only_buffers', true));
    U0 = BE2_pack_unknown_qv(q, v);
    U1 = BE2_pack_unknown_qv_buffered(q, v, buffer, opts);
    [q0, v0] = BE2_unpack_unknown_qv(U0, ops);
    [q1, v1] = BE2_unpack_unknown_qv_buffered(U1, ops, buffer, opts);
    err = max([norm(U0(:) - U1(:), inf), norm(q0(:) - q1(:), inf), ...
        norm(v0(:) - v1(:), inf)]);

    bad_rejected = false;
    try
        BE2_pack_unknown_qv_buffered(q, v, struct('unknown', zeros(3, 1)), opts);
    catch
        bad_rejected = true;
    end
    if err ~= 0 || ~bad_rejected
        error('test_BE2_pack_unpack_unknown_qv_buffered:Failed', ...
            'buffered pack/unpack mismatch or bad buffer not rejected.');
    end

    diag = struct();
    diag.max_error_inf = err;
    diag.bad_buffer_rejected = bad_rejected;
    diag.vector_length = numel(U1);
end
