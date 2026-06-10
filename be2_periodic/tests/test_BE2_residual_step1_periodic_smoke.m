function diag = test_BE2_residual_step1_periodic_smoke()
%TEST_BE2_RESIDUAL_STEP1_PERIODIC_SMOKE Startup residual and analytic JVP.
    [qv_new, qv_old, p_old, closure_old, ops, params, opts] = setup_case();
    [R1, terms] = BE2_residual_step1_periodic( ...
        qv_new, qv_old, p_old, closure_old, ops, params, opts);
    if ~isvector(R1) || numel(R1) ~= 8 * ops.Nx * ops.Ny
        error('test_BE2_residual_step1_periodic_smoke:BadResidualShape', ...
            'step1 residual has the wrong shape.');
    end
    if any(~isfinite(R1(:)))
        error('test_BE2_residual_step1_periodic_smoke:NonFiniteResidual', ...
            'step1 residual contains NaN/Inf.');
    end
    [q_old, ~] = BE2_unpack_unknown_qv(qv_old, ops);
    if norm(terms.q_old(:) - q_old(:), inf) > 0 || ...
            terms.closure_old_projection_count ~= closure_old.proj_info.projection_count
        error('test_BE2_residual_step1_periodic_smoke:BadOldClosurePolicy', ...
            'step1 residual did not use the supplied old closure/state.');
    end

    direction = deterministic_direction(ops);
    Jw = BE2_jvp_step1_periodic(direction, qv_new, qv_old, closure_old, ops, params, opts);
    eps0 = 1.0e-6;
    rp = BE2_residual_step1_periodic(qv_new + eps0 .* direction, ...
        qv_old, p_old, closure_old, ops, params, opts);
    rm = BE2_residual_step1_periodic(qv_new - eps0 .* direction, ...
        qv_old, p_old, closure_old, ops, params, opts);
    audit_slope = (rp - rm) ./ (2 * eps0);
    relerr = norm(Jw(:) - audit_slope(:), 2) / max(1, norm(audit_slope(:), 2));
    if relerr > 5.0e-7
        error('test_BE2_residual_step1_periodic_smoke:BadJVP', ...
            'analytic step1 JVP relative error %.16e too large.', relerr);
    end

    diag = struct();
    diag.residual_norm = norm(R1(:), 2);
    diag.jvp_audit_relative_error = relerr;
    diag.closure_old_projection_count = terms.closure_old_projection_count;
    diag.used_old_q = true;
    diag.source_is_fft_startup = strcmp(terms.source, 'fft_first_order_startup');
end

function [qv_new, qv_old, p_old, closure_old, ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    qv_old = BE2_pack_unknown_qv(fields.q_cur, fields.v_cur);
    qv_new = BE2_pack_unknown_qv(fields.q_new, fields.v_tilde_new);
    p_old = fields.p_cur;
    closure_old = BE2_closure_from_qbar_periodic(fields.q_cur, params, opts);
end

function d = deterministic_direction(ops)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    v = zeros(ops.Ny, ops.Nx, 3);
    q(:, :, 1) = 0.002 * sin(X + Y);
    q(:, :, 2) = 0.001 * cos(X - Y);
    q(:, :, 3) = 0.0015 * sin(Y);
    q(:, :, 4) = 0.001 * cos(X);
    q(:, :, 5) = 0.0012 * sin(2 * X - Y);
    v(:, :, 1) = 0.003 * cos(X);
    v(:, :, 2) = 0.002 * sin(Y);
    v(:, :, 3) = 0.0025 * cos(X + Y);
    d = BE2_pack_unknown_qv(q, v);
end
