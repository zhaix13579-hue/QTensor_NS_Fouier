function diag = test_BE2_div_N_mu_periodic()
%TEST_BE2_DIV_N_MU_PERIODIC Tests div(N · mu) local term.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);

    closure = simple_closure(ops);
    mu_zero = zeros(ops.Ny, ops.Nx, 5);
    div_zero_mu = BE2_div_N_mu_periodic(closure, mu_zero, ops, struct(), struct());
    zero_mu_error = norm(div_zero_mu(:), inf);
    assert_below(zero_mu_error, 2e-13, 'zero mu');

    closure_const = simple_closure(ops);
    closure_const.N = repmat(reshape(eye(5), 1, 1, 5, 5), ops.Ny, ops.Nx, 1, 1);
    mu_const = repmat(reshape([0.2, -0.1, 0.05, 0.03, -0.02], 1, 1, 5), ops.Ny, ops.Nx, 1);
    div_const = BE2_div_N_mu_periodic(closure_const, mu_const, ops, struct(), struct());
    const_error = norm(div_const(:), inf);
    assert_below(const_error, 2e-13, 'constant N and mu');

    closure_manual = simple_closure(ops);
    closure_manual.N(:, :, 1, 1) = 1;
    X = ops.X;
    Y = ops.Y;
    mu = zeros(ops.Ny, ops.Nx, 5);
    mu(:, :, 1) = sin(X) + cos(2 * Y);
    div_manual = BE2_div_N_mu_periodic(closure_manual, mu, ops, struct(), struct());
    expected = zeros(ops.Ny, ops.Nx, 3);
    expected(:, :, 1) = -2/3 * cos(X);
    expected(:, :, 2) = -2/3 * sin(2 * Y);
    manual_error = relerr(div_manual, expected);
    assert_below(manual_error, 4e-13, 'simple block manual div N mu');

    ops_real = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('c24', 0.05));
    opts = BE2_default_options(struct('epsilon_projection', 2e-2, 'closure_diagnostics', true));
    qbar = smooth_q(ops_real, 0.0);
    real_closure = BE2_closure_from_qbar_periodic(qbar, params, opts);
    real_mu = smooth_mu(ops_real);
    div_real = BE2_div_N_mu_periodic(real_closure, real_mu, ops_real, params, opts);
    if ~isequal(size(div_real), [ops_real.Ny, ops_real.Nx, 3]) || any(~isfinite(div_real(:)))
        error('test_BE2_div_N_mu_periodic:RealClosureFailed', ...
            'real closure result has wrong size or NaN/Inf.');
    end

    diag = struct();
    diag.zero_mu_inf = zero_mu_error;
    diag.constant_N_mu_inf = const_error;
    diag.simple_block_relative_error = manual_error;
    diag.real_closure_norm = norm(div_real(:), 2);
end

function closure = simple_closure(ops)
    closure = struct();
    closure.qbar_proj = zeros(ops.Ny, ops.Nx, 5);
    closure.N = zeros(ops.Ny, ops.Nx, 5, 5);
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

function mu = smooth_mu(ops)
    X = ops.X;
    Y = ops.Y;
    mu = zeros(ops.Ny, ops.Nx, 5);
    mu(:, :, 1) = 0.1 * sin(X);
    mu(:, :, 2) = 0.2 * cos(Y);
    mu(:, :, 3) = 0.05 * sin(X + Y);
    mu(:, :, 4) = 0.04 * cos(X - Y);
    mu(:, :, 5) = 0.03 * sin(2 * X - Y);
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_div_N_mu_periodic:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
