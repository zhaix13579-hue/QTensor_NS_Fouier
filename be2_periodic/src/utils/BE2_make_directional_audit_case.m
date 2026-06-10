function audit = BE2_make_directional_audit_case(case_name, opts)
%BE2_MAKE_DIRECTIONAL_AUDIT_CASE Build coupled residual directional audit data.
%   Centered differences are used only here to create test fixtures for
%   future analytic coupled JVP work.  This is not a production matvec.
    if nargin < 1 || isempty(case_name)
        case_name = 'coupled_residual_direction_v1';
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end

    switch char(case_name)
        case 'coupled_residual_direction_v1'
            [ops, params, residual_opts, fields] = audit_case(opts);
        otherwise
            error('BE2_make_directional_audit_case:UnknownCase', ...
                'unknown directional audit case "%s".', char(case_name));
    end

    U_base = fields.U_new_vec;
    dU = make_direction(ops);
    fd_eps_list = [1e-4; 3e-5; 1e-5; 3e-6];
    assert_direction_admissible(U_base, dU, fd_eps_list, ops, residual_opts);

    R_base = BE2_residual_coupled_second_order_periodic( ...
        U_base, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ...
        fields.p_cur, ops, params, residual_opts);
    fd_directional_derivatives = zeros(numel(R_base), numel(fd_eps_list));
    for k = 1:numel(fd_eps_list)
        fd_directional_derivatives(:, k) = centered_directional_difference( ...
            U_base, dU, fd_eps_list(k), fields, ops, params, residual_opts);
    end
    fd_convergence_ratios = convergence_ratios(fd_directional_derivatives);

    audit = struct();
    audit.version = 1;
    audit.case_name = char(case_name);
    audit.Nx = ops.Nx;
    audit.Ny = ops.Ny;
    audit.params = params;
    audit.opts_relevant = relevant_options(residual_opts);
    audit.q_cur = fields.q_cur;
    audit.q_prev = fields.q_prev;
    audit.v_cur = fields.v_cur;
    audit.v_prev = fields.v_prev;
    audit.p_cur = fields.p_cur;
    audit.U_base = U_base;
    audit.dU = dU;
    audit.R_base = R_base;
    audit.fd_eps_list = fd_eps_list;
    audit.fd_directional_derivatives = fd_directional_derivatives;
    audit.fd_convergence_ratios = fd_convergence_ratios;
    audit.R_base_norm = norm(R_base(:), 2);
    audit.dU_norm = norm(dU(:), 2);
end

function [ops, params, opts, fields] = audit_case(user_opts)
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 8.0e-5, 'rho_s', 1.15, ...
        'eta', 0.75, 'c', 0.85, 'zeta', 1.05, 'I22', 0.9, 'm0', 1.25, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.12, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'admissibility_margin', 1e-10, ...
        'return_full_context_terms', true));
    opts = merge_options(opts, user_opts);
    fields = BE2_make_deterministic_fields(ops, params, opts, 37);
end

function dU = make_direction(ops)
    X = ops.X;
    Y = ops.Y;
    dq = zeros(ops.Ny, ops.Nx, 5);
    dq(:, :, 1) = 0.20 * sin(X + 0.3);
    dq(:, :, 2) = 0.15 * cos(Y - 0.1);
    dq(:, :, 3) = 0.10 * sin(X + Y);
    dq(:, :, 4) = 0.08 * cos(X - Y);
    dq(:, :, 5) = 0.06 * sin(2 * X - Y);

    dv = zeros(ops.Ny, ops.Nx, 3);
    dv(:, :, 1) = 0.30 * cos(X);
    dv(:, :, 2) = 0.25 * sin(Y + 0.2);
    dv(:, :, 3) = 0.20 * cos(X - Y);

    dU = BE2_pack_unknown_qv(dq, dv);
    dU = dU ./ norm(dU(:), 2);
end

function Jfd = centered_directional_difference(U_base, dU, eps_fd, fields, ops, params, opts)
    R_plus = BE2_residual_coupled_second_order_periodic( ...
        U_base + eps_fd .* dU, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ...
        fields.p_cur, ops, params, opts);
    R_minus = BE2_residual_coupled_second_order_periodic( ...
        U_base - eps_fd .* dU, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ...
        fields.p_cur, ops, params, opts);
    Jfd = (R_plus - R_minus) ./ (2 * eps_fd);
end

function ratios = convergence_ratios(J)
    if size(J, 2) < 3
        ratios = [];
        return;
    end
    diffs = zeros(size(J, 2) - 1, 1);
    for k = 1:numel(diffs)
        diffs(k) = norm(J(:, k) - J(:, k + 1), 2);
    end
    ratios = diffs(1:end-1) ./ max(diffs(2:end), eps);
end

function assert_direction_admissible(U_base, dU, eps_list, ops, opts)
    for k = 1:numel(eps_list)
        [q_plus, ~] = BE2_unpack_unknown_qv(U_base + eps_list(k) .* dU, ops);
        [q_minus, ~] = BE2_unpack_unknown_qv(U_base - eps_list(k) .* dU, ops);
        if ~BE2_is_qfield_admissible(q_plus, opts) || ~BE2_is_qfield_admissible(q_minus, opts)
            error('BE2_make_directional_audit_case:InadmissibleDirection', ...
                'direction makes q inadmissible for eps %.16e.', eps_list(k));
        end
    end
end

function out = merge_options(base, override)
    out = base;
    names = fieldnames(override);
    for k = 1:numel(names)
        out.(names{k}) = override.(names{k});
    end
end

function out = relevant_options(opts)
    names = {'radau_nq', 'epsilon_projection', 'closure_diagnostics', ...
        'admissibility_margin', 'return_full_context_terms', ...
        'use_projected_qbar_everywhere', 'debug_c24_zero'};
    out = struct();
    for k = 1:numel(names)
        out.(names{k}) = opts.(names{k});
    end
end
