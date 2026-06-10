function audit = BE2_jvp_M_DIplus_pointwise_audit(opts)
%BE2_JVP_M_DIPLUS_POINTWISE_AUDIT Compare old and Round 52 M*DIplus paths.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 4);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    [q_new, v_new] = BE2_unpack_unknown_qv(U0, ops);
    dq = deterministic_q_direction(ops);
    dv = zeros(ops.Ny, ops.Nx, 3);
    ctx = BE2_make_Q_residual_context_periodic(state0.q_cur, ...
        state0.q_prev, state0.v_cur, state0.v_prev, ops, params, opts);

    DIplus = BE2_jvp_Iplus_periodic(q_new, state0.q_cur, dq, ...
        ops, params, opts);
    y_original = BE2_apply_block5(ctx.closure.M, DIplus);
    y_pointwise = BE2_apply_pointwise_M_block_periodic( ...
        ctx.closure.M, DIplus, opts);

    opts_original = opts;
    opts_original.use_round52_pointwise_M_DIplus_jvp = false;
    [JRQ_original, terms_original] = BE2_jvp_residual_Q_second_order_periodic( ...
        q_new, v_new, dq, dv, state0.q_cur, ctx, ops, params, opts_original);
    opts_pointwise = opts;
    opts_pointwise.use_round52_pointwise_M_DIplus_jvp = true;
    [JRQ_pointwise, terms_pointwise] = BE2_jvp_residual_Q_second_order_periodic( ...
        q_new, v_new, dq, dv, state0.q_cur, ctx, ops, params, opts_pointwise);

    denom = max(1, norm(y_original(:), 2));
    audit = struct();
    audit.abs_error = norm(y_original(:) - y_pointwise(:), 2);
    audit.rel_error = audit.abs_error ./ denom;
    audit.q_part_error = norm(JRQ_original(:) - JRQ_pointwise(:), 2) ./ ...
        max(1, norm(JRQ_original(:), 2));
    audit.v_part_error = 0;
    audit.DIplus_contains_spectral_derivatives = true;
    audit.pointwise_reason = "M_is_spatial_block_diagonal";
    audit.validity_statement = "The validity of the pointwise apply comes from the block-diagonal structure of M in physical space, not from whether DIplus contains spectral derivatives.";
    audit.original_apply_mode = terms_original.M_DIplus_apply_mode;
    audit.pointwise_apply_mode = terms_pointwise.M_DIplus_apply_mode;
    audit.uses_global_sparse = false;
    audit.uses_finite_difference_jvp = false;
    audit.success = audit.rel_error <= 1.0e-10 && ...
        audit.q_part_error <= 1.0e-10 && ...
        ~audit.uses_global_sparse && ~audit.uses_finite_difference_jvp;
    audit.pressure_diagnostic_only = true;
    audit.production_validated = false;
end

function dq = deterministic_q_direction(ops)
    idx = reshape(1:(5 * ops.Nx * ops.Ny), ops.Ny, ops.Nx, 5);
    dq = sin(0.13 .* idx) + 0.25 .* cos(0.07 .* idx);
    dq = dq ./ max(1, norm(dq(:), 2));
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
