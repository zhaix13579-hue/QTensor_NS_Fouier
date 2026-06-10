function diag = test_BE2_state_pack_unpack()
%TEST_BE2_STATE_PACK_UNPACK Verify Q mapping and state packing.
    rng(101);
    q = randn(5, 1) * 0.1;
    Q = BE2_q5_to_Qmat(q);
    q_back = BE2_Qmat_to_q5(Q);

    vector_roundtrip = norm(q_back - q, inf);
    vector_symmetry = norm(Q - Q.', inf);
    vector_trace = abs(trace(Q));

    assert_below(vector_roundtrip, 5e-15, 'single-point q -> Q -> q failed');
    assert_below(vector_symmetry, 5e-15, 'single-point Q symmetry failed');
    assert_below(vector_trace, 5e-15, 'single-point trace-free check failed');

    Ny = 5;
    Nx = 4;
    qfield = randn(Ny, Nx, 5) * 0.05;
    Qfield = BE2_q5_to_Qmat(qfield);
    qfield_back = BE2_Qmat_to_q5(Qfield);
    field_roundtrip = norm(qfield_back(:) - qfield(:), inf);
    assert_below(field_roundtrip, 5e-15, 'field q -> Q -> q failed');

    max_symmetry = 0;
    max_trace = 0;
    for j = 1:Ny
        for i = 1:Nx
            Qloc = squeeze(Qfield(j, i, :, :));
            max_symmetry = max(max_symmetry, norm(Qloc - Qloc.', inf));
            max_trace = max(max_trace, abs(trace(Qloc)));
        end
    end
    assert_below(max_symmetry, 5e-15, 'field Q symmetry failed');
    assert_below(max_trace, 5e-15, 'field trace-free check failed');

    vfield = randn(Ny, Nx, 3);
    state = BE2_pack_state(qfield, vfield);
    [q_unpack, v_unpack] = BE2_unpack_state(state, Nx, Ny);
    pack_q_err = norm(q_unpack(:) - qfield(:), inf);
    pack_v_err = norm(v_unpack(:) - vfield(:), inf);
    assert_below(pack_q_err, 0, 'packed Q changed');
    assert_below(pack_v_err, 0, 'packed velocity changed');

    diag = struct();
    diag.vector_roundtrip_inf = vector_roundtrip;
    diag.vector_symmetry_inf = vector_symmetry;
    diag.vector_trace_abs = vector_trace;
    diag.field_roundtrip_inf = field_roundtrip;
    diag.field_symmetry_inf = max_symmetry;
    diag.field_trace_abs = max_trace;
    diag.pack_q_inf = pack_q_err;
    diag.pack_v_inf = pack_v_err;
end

function assert_below(value, tol, msg)
    if value > tol
        error('test_BE2_state_pack_unpack:Failed', '%s: %.16e > %.16e', msg, value, tol);
    end
end

