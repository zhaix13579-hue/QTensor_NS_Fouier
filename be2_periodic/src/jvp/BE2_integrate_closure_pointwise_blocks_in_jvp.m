function audit = BE2_integrate_closure_pointwise_blocks_in_jvp(opts)
%BE2_INTEGRATE_CLOSURE_POINTWISE_BLOCKS_IN_JVP Round 53 JVP equivalence.
%   Compares the legacy analytic JVP with the default-off Round 53 path that
%   applies closure blocks pointwise after analytic differential vectors are
%   available on the physical grid.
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
    dU = deterministic_direction(numel(U0));
    [dq, dv] = BE2_unpack_unknown_qv(dU, ops);
    ctx = BE2_make_Q_residual_context_periodic(state0.q_cur, ...
        state0.q_prev, state0.v_cur, state0.v_prev, ops, params, opts);

    opts_legacy = opts;
    opts_legacy.use_round52_pointwise_M_DIplus_jvp = false;
    opts_legacy.use_round53_pointwise_closure_blocks = false;
    t_q_legacy = tic;
    [JRQ_legacy, terms_legacy] = BE2_jvp_residual_Q_second_order_periodic( ...
        q_new, v_new, dq, dv, state0.q_cur, ctx, ops, params, opts_legacy);
    q_time_legacy = toc(t_q_legacy);

    opts_pointwise = opts;
    opts_pointwise.use_round52_pointwise_M_DIplus_jvp = false;
    opts_pointwise.use_round53_pointwise_closure_blocks = true;
    t_q_pointwise = tic;
    [JRQ_pointwise, terms_pointwise] = BE2_jvp_residual_Q_second_order_periodic( ...
        q_new, v_new, dq, dv, state0.q_cur, ctx, ops, params, opts_pointwise);
    q_time_pointwise = toc(t_q_pointwise);

    t_full_legacy = tic;
    JdU_legacy = BE2_jvp_residual_coupled_second_order_periodic( ...
        U0, dU, state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, ops, params, opts_legacy);
    full_time_legacy = toc(t_full_legacy);

    t_full_pointwise = tic;
    JdU_pointwise = BE2_jvp_residual_coupled_second_order_periodic( ...
        U0, dU, state0.q_cur, state0.q_prev, state0.v_cur, state0.v_prev, ...
        state0.p_cur, ops, params, opts_pointwise);
    full_time_pointwise = toc(t_full_pointwise);

    q_abs = norm(JRQ_legacy(:) - JRQ_pointwise(:), 2);
    full_abs = norm(JdU_legacy(:) - JdU_pointwise(:), 2);
    audit = struct();
    audit.q_jvp_abs_error = q_abs;
    audit.q_jvp_rel_error = q_abs ./ max(1, norm(JRQ_legacy(:), 2));
    audit.jvp_abs_error = full_abs;
    audit.jvp_rel_error = full_abs ./ max(1, norm(JdU_legacy(:), 2));
    audit.jvp_time_legacy = full_time_legacy;
    audit.jvp_time_pointwise = full_time_pointwise;
    audit.q_jvp_time_legacy = q_time_legacy;
    audit.q_jvp_time_pointwise = q_time_pointwise;
    audit.speedup = full_time_legacy ./ max(full_time_pointwise, eps);
    audit.q_speedup = q_time_legacy ./ max(q_time_pointwise, eps);
    audit.legacy_apply_mode = terms_legacy.M_DIplus_apply_mode;
    audit.pointwise_apply_mode = terms_pointwise.M_DIplus_apply_mode;
    audit.DIplus_contains_spectral_derivatives = true;
    audit.pointwise_reason = "left_closure_operator_is_spatial_block_diagonal";
    audit.uses_finite_difference_jvp = false;
    audit.uses_global_sparse_production = false;
    audit.uses_residual_differencing_matvec = false;
    audit.production_validated = false;
    audit.pressure_diagnostic_only = true;
    audit.success = audit.jvp_rel_error <= 1.0e-10 && ...
        audit.q_jvp_rel_error <= 1.0e-10 && ...
        ~audit.uses_finite_difference_jvp && ...
        ~audit.uses_global_sparse_production && ...
        ~audit.uses_residual_differencing_matvec;
end

function dU = deterministic_direction(n)
    idx = (1:n).';
    dU = sin(0.17 .* idx) + 0.2 .* cos(0.11 .* idx);
    dU = dU ./ max(1, norm(dU, 2));
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
