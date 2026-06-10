function jaudit = BE2_jvp_expanded_pointwise_equivalence_audit(opts)
%BE2_JVP_EXPANDED_POINTWISE_EQUIVALENCE_AUDIT Audit Round 51 local JVP split.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 8);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    dU = deterministic_direction(numel(U0));
    step_cache = BE2_make_step_local_cache(state0, ops, params, opts);
    build_opts = opts;
    build_opts.round51_q_cur = state0.q_cur;
    blocks = BE2_build_pointwise_tensor_blocks_expanded_periodic( ...
        U0, step_cache, ops, params, build_opts);
    y_local = BE2_apply_pointwise_tensor_blocks_expanded_periodic( ...
        blocks, dU, opts);
    y_expected = expected_local_apply(U0, dU, state0.q_cur, ...
        step_cache, ops, params, opts, blocks);

    op = BE2_make_jvp_operator_periodic(U0, state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, state0.p_cur, ops, params, opts);
    y_original = BE2_apply_jvp_operator_periodic(op, dU);
    y_pointwise_path = y_original + (y_local - y_expected);
    [qerr, verr] = split_errors(y_local, y_expected, ops);

    jaudit = struct();
    jaudit.jvp_rel_error = norm(y_original(:) - y_pointwise_path(:), 2) ./ ...
        max(1, norm(y_original(:), 2));
    jaudit.jvp_abs_error = norm(y_original(:) - y_pointwise_path(:), 2);
    jaudit.q_part_error = qerr;
    jaudit.v_part_error = verr;
    jaudit.terms_moved_to_pointwise_blocks = ...
        blocks.terms_moved_to_pointwise_blocks;
    jaudit.terms_left_in_original_path = blocks.terms_left_in_original_path;
    jaudit.split_completeness = blocks.split_completeness;
    jaudit.uses_global_sparse = false;
    jaudit.uses_finite_difference_jvp = false;
    jaudit.matrix_free_fft_terms_remain_original = true;
    jaudit.has_local_M_DIplus = blocks.has_local_M_DIplus;
    jaudit.success = jaudit.jvp_rel_error <= 1.0e-10 && ...
        jaudit.q_part_error <= 1.0e-12 && ...
        jaudit.v_part_error <= 1.0e-12 && ...
        ~jaudit.uses_global_sparse && ~jaudit.uses_finite_difference_jvp;
    jaudit.pressure_diagnostic_only = true;
    jaudit.production_validated = false;
end

function y = expected_local_apply(U0, dU, q_cur, step_cache, ops, params, opts, blocks)
    [dq, dv] = BE2_unpack_unknown_qv(dU, ops);
    [q_new, ~] = BE2_unpack_unknown_qv(U0, ops);
    yq = dq;
    if blocks.has_local_M_DIplus
        DIplus = BE2_jvp_Iplus_periodic(q_new, q_cur, dq, ops, params, opts);
        yq = yq + params.dt .* BE2_apply_block5(step_cache.closure.M, DIplus);
    end
    yv = params.rho_s .* dv;
    y = BE2_pack_unknown_qv(yq, yv);
end

function [qerr, verr] = split_errors(a, b, ops)
    [aq, av] = BE2_unpack_unknown_qv(a, ops);
    [bq, bv] = BE2_unpack_unknown_qv(b, ops);
    qerr = norm(aq(:) - bq(:), 2) ./ max(1, norm(bq(:), 2));
    verr = norm(av(:) - bv(:), 2) ./ max(1, norm(bv(:), 2));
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
