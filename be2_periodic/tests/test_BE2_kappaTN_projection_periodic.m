function diag = test_BE2_kappaTN_projection_periodic()
%TEST_BE2_KAPPATN_PROJECTION_PERIODIC Verify kappa^T N projection.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    params = BE2_default_params();
    opts = BE2_default_options(struct('closure_diagnostics', true));

    closure_simple = simple_closure(ops);
    v_const = ones(ops.Ny, ops.Nx, 3);
    KN_const = BE2_kappaTN_projection_periodic(v_const, closure_simple, ops, params, opts);
    const_error = norm(KN_const(:), inf);
    assert_below(const_error, 5e-13, 'constant velocity KN');

    v = smooth_v(ops);
    [vx, vy] = BE2_periodic_derivatives(v, ops);
    KN = BE2_kappaTN_projection_periodic(v, closure_simple, ops, params, opts);
    expected = zeros(ops.Ny, ops.Nx, 5);
    expected(:, :, 1) = (1/3) .* vy(:, :, 2) - (2/3) .* vx(:, :, 1);
    simple_error = relerr(KN, expected);
    assert_below(simple_error, 2e-14, 'simple N projection');

    qbar = admissible_qbar(ops);
    closure_real = BE2_closure_from_qbar_periodic(qbar, params, opts);
    KN_real = BE2_kappaTN_projection_periodic(v, closure_real, ops, params, opts);
    if ~isequal(size(KN_real), [ops.Ny, ops.Nx, 5]) || any(~isfinite(KN_real(:)))
        error('test_BE2_kappaTN_projection_periodic:RealClosureFailed', ...
            'real closure KN has wrong size or NaN/Inf.');
    end

    diag = struct();
    diag.constant_error = const_error;
    diag.simple_relative_error = simple_error;
    diag.real_closure_norm = norm(KN_real(:), 2);
    diag.real_closure_projection_count = closure_real.proj_info.projection_count;
end

function closure = simple_closure(ops)
    closure = struct();
    closure.qbar_proj = zeros(ops.Ny, ops.Nx, 5);
    closure.N = zeros(ops.Ny, ops.Nx, 5, 5);
    closure.N(:, :, 1, 1) = 1;
end

function v = smooth_v(ops)
    X = ops.X;
    Y = ops.Y;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = sin(X) .* cos(Y);
    v(:, :, 2) = cos(2 * X - Y);
    v(:, :, 3) = sin(3 * X + Y);
end

function q = admissible_qbar(ops)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.030 + 0.004 * sin(X);
    q(:, :, 2) = 0.012 + 0.003 * cos(Y);
    q(:, :, 3) = 0.006 * sin(X + Y);
    q(:, :, 4) = 0.005 * cos(X - Y);
    q(:, :, 5) = 0.004 * sin(2 * X - Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_kappaTN_projection_periodic:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
