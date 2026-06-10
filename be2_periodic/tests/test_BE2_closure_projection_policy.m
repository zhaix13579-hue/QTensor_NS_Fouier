function diag = test_BE2_closure_projection_policy()
%TEST_BE2_CLOSURE_PROJECTION_POLICY qbar is raw; closure input is projected.
    opts = BE2_default_options(struct('epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'closure_fail_on_error', true));
    params = BE2_default_params();
    Ny = 4;
    Nx = 4;

    q_prev = zeros(Ny, Nx, 5);
    q_cur = q_prev;
    q_cur(:, :, 1) = 1.2;
    [qbar, ~] = BE2_compute_qbar(q_cur, q_prev);
    formula = 1.5 .* q_cur - 0.5 .* q_prev;
    raw_qbar_error = norm(qbar(:) - formula(:), inf);
    assert_below(raw_qbar_error, 0, 'raw qbar formula');

    raw_before = qbar;
    closure_bad = BE2_closure_from_qbar_periodic(qbar, params, opts);
    raw_after_error = norm(qbar(:) - raw_before(:), inf);
    assert_below(raw_after_error, 0, 'closure mutated qbar input');
    if closure_bad.proj_info.projection_count <= 0
        error('test_BE2_closure_projection_policy:ProjectionMissing', ...
            'closure did not project an inadmissible qbar.');
    end
    projected_change = norm(closure_bad.qbar_proj(:) - qbar(:), inf);
    assert_above(projected_change, 1.0e-3, 'projected qbar change');

    q_inside = zeros(Ny, Nx, 5);
    q_inside(:, :, 1) = 0.03;
    q_inside(:, :, 2) = -0.01;
    q_inside(:, :, 3) = 0.004;
    closure_inside = BE2_closure_from_qbar_periodic(q_inside, params, opts);
    inside_projection_error = norm(closure_inside.qbar_proj(:) - q_inside(:), inf);
    assert_below(inside_projection_error, 5.0e-15, 'admissible qbar projection');

    diag = struct();
    diag.raw_qbar_error = raw_qbar_error;
    diag.raw_after_error = raw_after_error;
    diag.projected_change_inf = projected_change;
    diag.interior_projection_error = inside_projection_error;
    diag.inadmissible_projection_count = closure_bad.proj_info.projection_count;
    diag.interior_projection_count = closure_inside.proj_info.projection_count;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_closure_projection_policy:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end

function assert_above(value, floor_value, name)
    if value <= floor_value
        error('test_BE2_closure_projection_policy:Failed', ...
            '%s value %.16e <= %.16e', name, value, floor_value);
    end
end
