function diag = test_BE2_project_velocity_first_order()
%TEST_BE2_PROJECT_VELOCITY_FIRST_ORDER First-order startup projection policy.
    [ops, params] = setup_case();
    X = ops.X;
    Y = ops.Y;
    v_tilde = zeros(ops.Ny, ops.Nx, 3);
    v_tilde(:, :, 1) = 0.07 * sin(X) + 0.02 * cos(X + Y);
    v_tilde(:, :, 2) = 0.05 * cos(Y) - 0.03 * sin(X - Y);
    v_tilde(:, :, 3) = 0.04 * sin(X + 2 * Y);
    p_old = 0.03 * sin(X - Y);
    p_old = p_old - mean(p_old(:));

    [v1, p1, info1] = BE2_project_velocity_first_order(v_tilde, p_old, ops, params);
    [v2, p2, info2] = BE2_project_velocity_second_order(v_tilde, p_old, ops, params);

    if info1.div_after_norm > 1.0e-10
        error('test_BE2_project_velocity_first_order:DivergenceLarge', ...
            'first-order projection divergence %.16e too large.', info1.div_after_norm);
    end
    if abs(mean(p1(:))) > 1.0e-12 || abs(mean(p2(:))) > 1.0e-12
        error('test_BE2_project_velocity_first_order:PressureMean', ...
            'projected pressure should have zero mean.');
    end
    if norm(v1(:, :, 3) - v_tilde(:, :, 3), 2) > 1.0e-14
        error('test_BE2_project_velocity_first_order:V3Changed', ...
            'pressure projection must not change v3.');
    end
    if norm(v1(:) - v2(:), inf) > 1.0e-13
        error('test_BE2_project_velocity_first_order:VelocityMismatch', ...
            'first- and second-order projections should produce the same velocity.');
    end

    phi = info1.phi;
    p1_expected = p_old + phi;
    p1_expected = p1_expected - mean(p1_expected(:));
    p2_expected = p_old + 2 * phi;
    p2_expected = p2_expected - mean(p2_expected(:));
    if norm(p1(:) - p1_expected(:), inf) > 1.0e-13 || ...
            norm(p2(:) - p2_expected(:), inf) > 1.0e-13
        error('test_BE2_project_velocity_first_order:BadPressureFactor', ...
            'first- and second-order pressure factors are not as expected.');
    end
    if norm(p2(:) - p1(:), 2) <= 1.0e-10
        error('test_BE2_project_velocity_first_order:PressureNotDistinct', ...
            'first- and second-order pressure updates should be distinct.');
    end

    diag = struct();
    diag.first_order_pressure_update_factor = info1.pressure_update_factor;
    diag.first_order_div_after = info1.div_after_norm;
    diag.second_order_div_after = info2.div_after_norm;
    diag.pressure_factor_difference_norm = norm(p2(:) - p1(:), 2);
    diag.v3_change_norm = info1.v3_change_norm;
    diag.pressure_mean = mean(p1(:));
end

function [ops, params] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1));
end
