function diag = test_BE2_jvp_coupled_frozen_context()
%TEST_BE2_JVP_COUPLED_FROZEN_CONTEXT Tests coupled frozen-context JVP.
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat');
    s = load(fixture_path, 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);

    [JdU, terms] = BE2_jvp_residual_coupled_second_order_periodic( ...
        audit.U_base, audit.dU, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    if ~isvector(JdU) || numel(JdU) ~= numel(audit.U_base) || any(~isfinite(JdU(:)))
        error('test_BE2_jvp_coupled_frozen_context:InvalidJVP', ...
            'JdU has wrong shape or NaN/Inf.');
    end

    [~, stable_idx] = min_pairwise_difference(audit.fd_directional_derivatives);
    J_fixture = audit.fd_directional_derivatives(:, stable_idx);
    fixture_error = relerr(JdU, J_fixture);

    eps_fd = audit.fd_eps_list(stable_idx);
    J_recomputed = centered_directional_difference(audit.U_base, audit.dU, eps_fd, audit, ops, opts);
    recomputed_error = relerr(JdU, J_recomputed);

    assert_below(fixture_error, 1e-5, 'coupled JVP fixture audit');
    assert_below(recomputed_error, 1e-5, 'coupled JVP recomputed audit');

    diag = struct();
    diag.fixture_relative_error = fixture_error;
    diag.recomputed_relative_error = recomputed_error;
    diag.selected_eps = eps_fd;
    diag.selected_eps_index = stable_idx;
    diag.JdU_norm = norm(JdU(:), 2);
    diag.JRQ_norm = terms.JRQ_norm;
    diag.JRv_norm = terms.JRv_norm;
end

function [min_diff, idx] = min_pairwise_difference(J)
    diffs = zeros(size(J, 2), 1);
    for k = 1:size(J, 2)
        diffs(k) = norm(J(:, k) - J(:, end), 2);
    end
    [min_diff, idx] = min(diffs);
    if idx == size(J, 2) && size(J, 2) > 1
        idx = size(J, 2) - 1;
    end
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

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_jvp_coupled_frozen_context:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
