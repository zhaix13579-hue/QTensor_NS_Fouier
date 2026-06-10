function diag = test_BE2_startup_pressure_policy()
%TEST_BE2_STARTUP_PRESSURE_POLICY First-order and second-order factors differ.
    [ops, params, v_tilde, p_old] = setup_case();
    [~, p_first, info_first] = BE2_project_velocity_first_order(v_tilde, p_old, ops, params);
    [~, p_second, ~] = BE2_project_velocity_second_order(v_tilde, p_old, ops, params);

    phi = info_first.phi;
    expect_first = p_old + phi;
    expect_first = expect_first - mean(expect_first(:));
    expect_second = p_old + 2 * phi;
    expect_second = expect_second - mean(expect_second(:));

    first_error = norm(p_first(:) - expect_first(:), inf);
    second_error = norm(p_second(:) - expect_second(:), inf);
    wrong_first_as_second = norm(p_first(:) - expect_second(:), 2);
    wrong_second_as_first = norm(p_second(:) - expect_first(:), 2);
    if first_error > 1.0e-13 || second_error > 1.0e-13
        error('test_BE2_startup_pressure_policy:BadPressurePolicy', ...
            'pressure update factors are not implemented as expected.');
    end
    if wrong_first_as_second <= 1.0e-10 || wrong_second_as_first <= 1.0e-10
        error('test_BE2_startup_pressure_policy:PolicyMixed', ...
            'first- and second-order pressure policies are not distinct.');
    end

    diag = struct();
    diag.first_order_factor = info_first.pressure_update_factor;
    diag.first_order_error = first_error;
    diag.second_order_error = second_error;
    diag.policy_difference_norm = norm(p_second(:) - p_first(:), 2);
end

function [ops, params, v_tilde, p_old] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1));
    X = ops.X;
    Y = ops.Y;
    v_tilde = zeros(ops.Ny, ops.Nx, 3);
    v_tilde(:, :, 1) = 0.08 * sin(X) + 0.03 * cos(Y);
    v_tilde(:, :, 2) = 0.04 * cos(X + Y);
    v_tilde(:, :, 3) = 0.02 * sin(X - Y);
    p_old = 0.01 * sin(X + Y);
    p_old = p_old - mean(p_old(:));
end
