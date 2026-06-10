function diag = test_BE2_coupled_directional_audit_fixture()
%TEST_BE2_COUPLED_DIRECTIONAL_AUDIT_FIXTURE Checks fixed directional audit data.
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat');
    s = load(fixture_path, 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);

    R_base = BE2_residual_coupled_second_order_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    cmp_R = BE2_compare_residuals(R_base, audit.R_base, ...
        struct('abs_tol', 1e-11, 'rel_tol', 1e-10));
    if ~cmp_R.passed
        error('test_BE2_coupled_directional_audit_fixture:RBaseMismatch', ...
            'R_base mismatch abs %.16e rel %.16e.', cmp_R.absolute_error, cmp_R.relative_error);
    end

    J_now = zeros(size(audit.fd_directional_derivatives));
    admissibility_error = 0;
    for k = 1:numel(audit.fd_eps_list)
        eps_fd = audit.fd_eps_list(k);
        J_now(:, k) = centered_directional_difference( ...
            audit.U_base, audit.dU, eps_fd, audit, ops, opts);
        admissibility_error = max(admissibility_error, direction_admissibility_error( ...
            audit.U_base, audit.dU, eps_fd, ops, opts));
    end
    cmp_J = BE2_compare_residuals(J_now, audit.fd_directional_derivatives, ...
        struct('abs_tol', 5e-10, 'rel_tol', 5e-10));
    if ~cmp_J.passed
        error('test_BE2_coupled_directional_audit_fixture:JfdMismatch', ...
            'directional derivatives mismatch abs %.16e rel %.16e.', ...
            cmp_J.absolute_error, cmp_J.relative_error);
    end

    diff_rel = zeros(numel(audit.fd_eps_list) - 1, 1);
    for k = 1:numel(diff_rel)
        diff_rel(k) = norm(J_now(:, k) - J_now(:, k + 1), 2) / max(1, norm(J_now(:, end), 2));
    end
    if any(~isfinite(J_now(:))) || any(diff_rel > 1e-9)
        error('test_BE2_coupled_directional_audit_fixture:UnstableJfd', ...
            'directional audit differences are not in the expected stable range.');
    end
    assert_below(admissibility_error, 0, 'direction q admissibility');

    diag = struct();
    diag.R_base_absolute_error = cmp_R.absolute_error;
    diag.R_base_relative_error = cmp_R.relative_error;
    diag.Jfd_absolute_error = cmp_J.absolute_error;
    diag.Jfd_relative_error = cmp_J.relative_error;
    diag.fd_eps_list = audit.fd_eps_list.';
    diag.fd_pairwise_relative_differences = diff_rel.';
    diag.fd_convergence_ratios = audit.fd_convergence_ratios.';
    diag.R_base_norm = norm(R_base(:), 2);
    diag.dU_norm = norm(audit.dU(:), 2);
    diag.q_admissibility_error = admissibility_error;
end

function Jfd = centered_directional_difference(U_base, dU, eps_fd, audit, ops, opts)
    R_plus = BE2_residual_coupled_second_order_periodic( ...
        U_base + eps_fd .* dU, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    R_minus = BE2_residual_coupled_second_order_periodic( ...
        U_base - eps_fd .* dU, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    Jfd = (R_plus - R_minus) ./ (2 * eps_fd);
end

function err = direction_admissibility_error(U_base, dU, eps_fd, ops, opts)
    [q_plus, ~] = BE2_unpack_unknown_qv(U_base + eps_fd .* dU, ops);
    [q_minus, ~] = BE2_unpack_unknown_qv(U_base - eps_fd .* dU, ops);
    [ok_plus, info_plus] = BE2_is_qfield_admissible(q_plus, opts);
    [ok_minus, info_minus] = BE2_is_qfield_admissible(q_minus, opts);
    err = double(~ok_plus) + double(~ok_minus);
    err = max(err, max(0, -info_plus.min_distance_to_lower));
    err = max(err, max(0, -info_plus.min_distance_to_upper));
    err = max(err, max(0, -info_minus.min_distance_to_lower));
    err = max(err, max(0, -info_minus.min_distance_to_upper));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_coupled_directional_audit_fixture:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
