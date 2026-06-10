function diag = test_BE2_projection_second_order()
%TEST_BE2_PROJECTION_SECOND_ORDER Verify periodic CN pressure correction.
    ops = BE2_periodic_operators(32, 32, 2*pi, 2*pi);
    params = BE2_default_params(struct('rho_s', 1.7, 'dt', 0.025));
    X = ops.X;
    Y = ops.Y;

    v_tilde = zeros(ops.Ny, ops.Nx, 3);
    v_tilde(:, :, 1) = sin(3*X) .* cos(2*Y);
    v_tilde(:, :, 2) = 0.7*cos(5*X) .* sin(4*Y);
    v_tilde(:, :, 3) = sin(X + 2*Y);
    p_old = cos(X) .* sin(Y);

    [v_new, p_new, info_general] = BE2_project_velocity_second_order(v_tilde, p_old, ops, params);
    div_before = info_general.div_before_norm;
    div_after = info_general.div_after_norm;
    v3_change = norm(reshape(v_new(:, :, 3) - v_tilde(:, :, 3), [], 1), inf);

    if div_before <= 1e-8
        error('test_BE2_projection_second_order:Failed', 'test velocity has tiny initial divergence');
    end
    if div_after / div_before > 1e-11
        error('test_BE2_projection_second_order:Failed', ...
            'projection did not reduce divergence enough: before %.16e, after %.16e', ...
            div_before, div_after);
    end
    if v3_change > 1e-14
        error('test_BE2_projection_second_order:Failed', 'v3 changed by %.16e', v3_change);
    end
    if abs(mean(p_new(:))) > 1e-14
        error('test_BE2_projection_second_order:Failed', 'pressure mean is not zero');
    end

    psi = sin(2*X) .* sin(3*Y);
    v_free = zeros(ops.Ny, ops.Nx, 3);
    [psi_x, psi_y] = BE2_periodic_gradient(psi, ops);
    v_free(:, :, 1) = psi_y;
    v_free(:, :, 2) = -psi_x;
    v_free(:, :, 3) = 0.25*cos(3*X - Y);
    [v_free_new, ~, info_free] = BE2_project_velocity_second_order(v_free, zeros(ops.Ny, ops.Nx), ops, params);
    rel_change_free = norm(v_free_new(:) - v_free(:), 2) / norm(v_free(:), 2);
    if rel_change_free > 1e-12
        error('test_BE2_projection_second_order:Failed', ...
            'divergence-free velocity changed too much: %.16e', rel_change_free);
    end

    diag = struct();
    diag.general_div_before_norm = div_before;
    diag.general_div_after_norm = div_after;
    diag.general_div_reduction_ratio = div_after / div_before;
    diag.general_v3_change_inf = v3_change;
    diag.pressure_mean = mean(p_new(:));
    diag.poisson_residual_rel = info_general.poisson_residual_rel;
    diag.divfree_div_before_norm = info_free.div_before_norm;
    diag.divfree_div_after_norm = info_free.div_after_norm;
    diag.divfree_velocity_relative_change = rel_change_free;
end

