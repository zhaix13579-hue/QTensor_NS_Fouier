function diag = test_BE2_jvp_step1_full_parameter_periodic()
%TEST_BE2_JVP_STEP1_FULL_PARAMETER_PERIODIC Analytic JVP audit.
    [U_new, q_old, v_old, p_old, closure_old, ops, params, opts] = setup_case();
    direction = deterministic_direction(ops);
    Jw = BE2_jvp_step1_full_parameter_periodic(direction, U_new, q_old, ...
        v_old, p_old, closure_old, ops, params, opts);
    if ~isvector(Jw) || numel(Jw) ~= 8 * ops.Nx * ops.Ny || any(~isfinite(Jw(:)))
        error('test_BE2_jvp_step1_full_parameter_periodic:BadJVPShape', ...
            'analytic startup JVP has wrong shape or nonfinite values.');
    end

    eps0 = 1.0e-6;
    rp = BE2_residual_step1_full_parameter_periodic(U_new + eps0 .* direction, ...
        q_old, v_old, p_old, closure_old, ops, params, opts);
    rm = BE2_residual_step1_full_parameter_periodic(U_new - eps0 .* direction, ...
        q_old, v_old, p_old, closure_old, ops, params, opts);
    audit_slope = (rp - rm) ./ (2 * eps0);
    relerr = norm(Jw(:) - audit_slope(:), 2) / max(1, norm(audit_slope(:), 2));
    if relerr > 5.0e-7
        error('test_BE2_jvp_step1_full_parameter_periodic:BadJVP', ...
            'full-parameter startup JVP relative error %.16e too large.', relerr);
    end

    src = fileread(which('BE2_jvp_step1_full_parameter_periodic'));
    forbidden = {'centered_directional_difference', 'R_plus', 'R_minus', 'Jfd'};
    for k = 1:numel(forbidden)
        if contains(src, forbidden{k})
            error('test_BE2_jvp_step1_full_parameter_periodic:ForbiddenProductionPattern', ...
                'analytic JVP source contains forbidden production pattern %s.', forbidden{k});
        end
    end

    diag = struct();
    diag.jvp_relative_error = relerr;
    diag.jvp_norm = norm(Jw(:), 2);
    diag.used_analytic_jvp = true;
end

function [U_new, q_old, v_old, p_old, closure_old, ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
    q_old = fields.q_cur;
    v_old = fields.v_cur;
    U_new = BE2_pack_unknown_qv(fields.q_new, fields.v_tilde_new);
    p_old = fields.p_cur;
    closure_old = BE2_closure_from_qbar_periodic(q_old, params, opts);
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
