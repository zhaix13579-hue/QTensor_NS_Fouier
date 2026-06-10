function diag = test_BE2_div_kappaM4_periodic()
%TEST_BE2_DIV_KAPPAM4_PERIODIC Tests div(kappa^T · M4) local term.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);

    closure = simple_closure(ops);
    closure.M4(:, :, 1, 1) = 1;
    v_const = repmat(reshape([0.1, -0.2, 0.05], 1, 1, 3), ops.Ny, ops.Nx, 1);
    div_const = BE2_div_kappaM4_periodic(v_const, closure, ops, struct(), struct());
    const_error = norm(div_const(:), inf);
    assert_below(const_error, 2e-13, 'constant velocity');

    X = ops.X;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = sin(X);
    div_manual = BE2_div_kappaM4_periodic(v, closure, ops, struct(), struct());
    expected = zeros(ops.Ny, ops.Nx, 3);
    expected(:, :, 1) = -29/45 * sin(X);
    manual_error = relerr(div_manual, expected);
    assert_below(manual_error, 4e-13, 'simple block manual div kappa M4');

    closure_zero = simple_closure(ops);
    v3 = zeros(ops.Ny, ops.Nx, 3);
    v3(:, :, 3) = sin(X);
    div_v3 = BE2_div_kappaM4_periodic(v3, closure_zero, ops, struct(), struct());
    v3_contribution_norm = norm(div_v3(:, :, 3), 2);
    if v3_contribution_norm < 1e-8
        error('test_BE2_div_kappaM4_periodic:MissingV3Contribution', ...
            'v3 x/y derivatives appear to have been dropped.');
    end

    ops_real = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('c24', 0.05));
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, 'closure_diagnostics', true));
    qbar = smooth_q(ops_real, 0.0);
    real_closure = BE2_closure_from_qbar_periodic(qbar, params, opts);
    real_v = smooth_v(ops_real, 0.1);
    div_real = BE2_div_kappaM4_periodic(real_v, real_closure, ops_real, params, opts);
    if ~isequal(size(div_real), [ops_real.Ny, ops_real.Nx, 3]) || any(~isfinite(div_real(:)))
        error('test_BE2_div_kappaM4_periodic:RealClosureFailed', ...
            'real closure result has wrong size or NaN/Inf.');
    end

    diag = struct();
    diag.constant_velocity_inf = const_error;
    diag.simple_block_relative_error = manual_error;
    diag.v3_contribution_norm = v3_contribution_norm;
    diag.real_closure_norm = norm(div_real(:), 2);
end

function closure = simple_closure(ops)
    closure = struct();
    closure.qbar_proj = zeros(ops.Ny, ops.Nx, 5);
    closure.M4 = zeros(ops.Ny, ops.Nx, 5, 5);
end

function q = smooth_q(ops, phase)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.020 + 0.003 * sin(X + phase);
    q(:, :, 2) = 0.010 + 0.002 * cos(Y - phase);
    q(:, :, 3) = 0.004 * sin(X + Y + phase);
    q(:, :, 4) = 0.003 * cos(X - Y + phase);
    q(:, :, 5) = 0.002 * sin(2 * X - Y + phase);
end

function v = smooth_v(ops, phase)
    X = ops.X;
    Y = ops.Y;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = 0.08 * sin(X + phase);
    v(:, :, 2) = 0.05 * cos(Y - phase);
    v(:, :, 3) = 0.03 * sin(X - Y + phase);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_div_kappaM4_periodic:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
