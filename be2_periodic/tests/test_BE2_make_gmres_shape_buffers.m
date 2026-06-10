function diag = test_BE2_make_gmres_shape_buffers()
%TEST_BE2_MAKE_GMRES_SHAPE_BUFFERS Shape-only buffer smoke.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    buffers = BE2_make_gmres_shape_buffers(ops, struct());
    if numel(buffers.unknown) ~= 8 * ops.Nx * ops.Ny || ...
            ~isempty(buffers.cached_krylov_vectors) || ...
            ~isempty(buffers.cached_preconditioned_vectors) || ...
            ~buffers.is_default_off
        error('test_BE2_make_gmres_shape_buffers:Failed', ...
            'GMRES shape buffers missing required properties.');
    end
    bad = buffers;
    bad.q = zeros(1, 1, 5);
    caught = false;
    try
        BE2_unpack_unknown_qv_buffered(zeros(8 * ops.Nx * ops.Ny, 1), ...
            ops, bad, struct('use_shape_only_buffers', true));
    catch
        caught = true;
    end
    if ~caught
        error('test_BE2_make_gmres_shape_buffers:NoSizeError', ...
            'wrong-size buffer should be rejected.');
    end
    diag = struct('unknown_length', numel(buffers.unknown), ...
        'wrong_size_rejected', caught);
end
