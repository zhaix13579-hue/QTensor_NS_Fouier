function diag = test_BE2_mu_wrappers()
%TEST_BE2_MU_WRAPPERS Verify periodic q-only chemistry wrappers.
%   Round 02 chemistry functions use Ny-by-Nx-by-5 fields on the Fourier
%   grid.  They also accept interleaved packed vectors with q(1:5:end)=q1(:).
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    params = BE2_default_params(struct('c02', 2.0, 'c21', 0.31, 'c22', 0.17, 'c24', 0.11));
    opts = BE2_default_options(struct('debug_c24_zero', false));

    q = smooth_q(ops);
    mu_p = BE2_mu_plus(q, ops, params, opts);
    mu_m = BE2_mu_minus(q, ops, params, opts);

    if ~isequal(size(mu_p), size(q)) || ~isequal(size(mu_m), size(q))
        error('test_BE2_mu_wrappers:SizeFailed', 'field output sizes do not match q.');
    end
    if any(~isfinite(mu_p(:))) || any(~isfinite(mu_m(:)))
        error('test_BE2_mu_wrappers:FiniteFailed', 'mu_plus or mu_minus contains NaN/Inf.');
    end

    qvec = pack_q(q);
    mu_p_vec = BE2_mu_plus(qvec, ops, params, opts);
    mu_m_vec = BE2_mu_minus(qvec.', ops, params, opts);
    packed_plus_error = relerr(unpack_q(mu_p_vec, ops), mu_p);
    packed_minus_error = relerr(unpack_q(mu_m_vec.', ops), mu_m);
    assert_below(packed_plus_error, 2e-14, 'packed mu_plus');
    assert_below(packed_minus_error, 2e-14, 'packed mu_minus');

    q_const = zeros(ops.Ny, ops.Nx, 5);
    values = [0.025, -0.018, 0.012, -0.010, 0.014];
    for comp = 1:5
        q_const(:, :, comp) = values(comp);
    end

    mu_p_const = BE2_mu_plus(q_const, ops, params, opts);
    mu_m_const = BE2_mu_minus(q_const, ops, params, opts);

    q_const_vec = pack_q(q_const);
    xi = Quasi_entropy2_dec1(q_const_vec);
    basis = [2/3, 2, 1/2, 1/2, 1/2];
    expected_plus = unpack_q(xi, ops);
    expected_minus = zeros(size(q_const));
    for comp = 1:5
        expected_plus(:, :, comp) = expected_plus(:, :, comp) + params.c24 * basis(comp) * values(comp);
        expected_minus(:, :, comp) = (params.c02 + params.c24) * basis(comp) * values(comp);
    end

    const_plus_error = relerr(mu_p_const, expected_plus);
    const_minus_error = relerr(mu_m_const, expected_minus);
    assert_below(const_plus_error, 3e-13, 'constant mu_plus');
    assert_below(const_minus_error, 3e-14, 'constant mu_minus');

    diag = struct();
    diag.max_abs_mu_plus = max(abs(mu_p(:)));
    diag.max_abs_mu_minus = max(abs(mu_m(:)));
    diag.packed_plus_relative_error = packed_plus_error;
    diag.packed_minus_relative_error = packed_minus_error;
    diag.constant_mu_plus_relative_error = const_plus_error;
    diag.constant_mu_minus_relative_error = const_minus_error;
end

function q = smooth_q(ops)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.030 * sin(X) .* cos(2 * Y);
    q(:, :, 2) = 0.022 * cos(2 * X) .* sin(Y);
    q(:, :, 3) = 0.018 * sin(2 * X + Y);
    q(:, :, 4) = 0.014 * cos(X - 2 * Y);
    q(:, :, 5) = 0.012 * sin(3 * X - Y);
end

function qvec = pack_q(q)
    cols = reshape(q, [], 5);
    qvec = reshape(cols.', [], 1);
end

function q = unpack_q(qvec, ops)
    cols = reshape(qvec(:), 5, []).';
    q = reshape(cols, ops.Ny, ops.Nx, 5);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_mu_wrappers:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
