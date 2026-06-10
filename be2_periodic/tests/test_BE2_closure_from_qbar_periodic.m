function diag = test_BE2_closure_from_qbar_periodic()
%TEST_BE2_CLOSURE_FROM_QBAR_PERIODIC Verify projected qbar closure wrapper.
    opts = BE2_default_options(struct('epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'closure_fail_on_error', true));
    params = BE2_default_params();
    Ny = 4;
    Nx = 4;

    q_adm = admissible_qbar(Ny, Nx);
    closure_adm = BE2_closure_from_qbar_periodic(q_adm, params, opts);
    check_closure_output(closure_adm, Ny, Nx, opts.epsilon_projection);
    if closure_adm.proj_info.projection_count ~= 0
        error('test_BE2_closure_from_qbar_periodic:ProjectionUnexpected', ...
            'admissible qbar should not require projection.');
    end

    q_bad = q_adm;
    q_bad(:, :, 1) = 1.2;
    closure_bad = BE2_closure_from_qbar_periodic(q_bad, params, opts);
    check_closure_output(closure_bad, Ny, Nx, opts.epsilon_projection);
    if closure_bad.proj_info.projection_count <= 0
        error('test_BE2_closure_from_qbar_periodic:ProjectionMissing', ...
            'out-of-range qbar did not trigger Q_epsilon projection.');
    end

    y = BE2_apply_block5(closure_adm.M, q_adm);
    assert_size(y, [Ny, Nx, 5], 'M*q field');
    if any(~isfinite(y(:)))
        error('test_BE2_closure_from_qbar_periodic:ApplyFailed', 'BE2_apply_block5 returned NaN/Inf.');
    end

    diag = struct();
    diag.admissible_projection_count = closure_adm.proj_info.projection_count;
    diag.projected_projection_count = closure_bad.proj_info.projection_count;
    diag.projected_max_correction = closure_bad.proj_info.max_correction_inf;
    diag.min_eig_M = min(closure_adm.closure_info.min_eig_M, closure_bad.closure_info.min_eig_M);
    diag.min_eig_M_inv = min(closure_adm.closure_info.min_eig_M_inv, closure_bad.closure_info.min_eig_M_inv);
    diag.max_cond_M = max(closure_adm.closure_info.max_cond_M, closure_bad.closure_info.max_cond_M);
end

function q = admissible_qbar(Ny, Nx)
    [X, Y] = meshgrid((0:Nx-1) * 2*pi / Nx, (0:Ny-1) * 2*pi / Ny);
    q = zeros(Ny, Nx, 5);
    q(:, :, 1) = 0.030 + 0.004 * sin(X);
    q(:, :, 2) = 0.012 + 0.003 * cos(Y);
    q(:, :, 3) = 0.006 * sin(X + Y);
    q(:, :, 4) = 0.005 * cos(X - Y);
    q(:, :, 5) = 0.004 * sin(2 * X - Y);
end

function check_closure_output(closure, Ny, Nx, epsilon)
    assert_size(closure.M, [Ny, Nx, 5, 5], 'M');
    assert_size(closure.M_inv, [Ny, Nx, 5, 5], 'M_inv');
    assert_size(closure.N, [Ny, Nx, 5, 5], 'N');
    assert_size(closure.M4, [Ny, Nx, 5, 5], 'M4');
    assert_size(closure.qbar_proj, [Ny, Nx, 5], 'qbar_proj');

    if closure.closure_info.num_failed ~= 0
        error('test_BE2_closure_from_qbar_periodic:ClosureFailed', ...
            'closure reported %d failed points.', closure.closure_info.num_failed);
    end
    if any(~isfinite(closure.M(:))) || any(~isfinite(closure.M_inv(:))) ...
            || any(~isfinite(closure.N(:))) || any(~isfinite(closure.M4(:)))
        error('test_BE2_closure_from_qbar_periodic:FiniteFailed', 'closure block contains NaN/Inf.');
    end
    if closure.closure_info.min_eig_M <= 0 || closure.closure_info.min_eig_M_inv <= 0
        error('test_BE2_closure_from_qbar_periodic:SPDCheckFailed', ...
            'expected positive local closure eigenvalues, got M %.16e M_inv %.16e.', ...
            closure.closure_info.min_eig_M, closure.closure_info.min_eig_M_inv);
    end

    Q = BE2_q5_to_Qmat(closure.qbar_proj);
    max_trace = 0;
    max_sym = 0;
    min_lower_margin = inf;
    min_upper_margin = inf;
    for j = 1:Ny
        for i = 1:Nx
            Qloc = squeeze(Q(j, i, :, :));
            max_trace = max(max_trace, abs(trace(Qloc)));
            max_sym = max(max_sym, norm(Qloc - Qloc.', inf));
            lambda = eig(Qloc);
            min_lower_margin = min(min_lower_margin, min(lambda) - (-1/3 + epsilon));
            min_upper_margin = min(min_upper_margin, (2/3 - 2 * epsilon) - max(lambda));
        end
    end
    assert_below(max_trace, 5e-14, 'qbar_proj trace');
    assert_below(max_sym, 5e-14, 'qbar_proj symmetry');
    if min_lower_margin < -5e-14 || min_upper_margin < -5e-14
        error('test_BE2_closure_from_qbar_periodic:ProjectionBoundsFailed', ...
            'projected eigenvalue margins lower %.16e upper %.16e.', ...
            min_lower_margin, min_upper_margin);
    end
end

function assert_size(value, expected, name)
    actual = size(value);
    if numel(actual) > numel(expected)
        actual = actual(1:numel(expected));
    end
    if ~isequal(actual, expected)
        error('test_BE2_closure_from_qbar_periodic:SizeFailed', ...
            '%s size is %s, expected %s.', name, mat2str(size(value)), mat2str(expected));
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_closure_from_qbar_periodic:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end
