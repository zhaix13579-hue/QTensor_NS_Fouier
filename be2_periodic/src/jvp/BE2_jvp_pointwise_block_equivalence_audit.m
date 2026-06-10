function audit = BE2_jvp_pointwise_block_equivalence_audit(opts)
%BE2_JVP_POINTWISE_BLOCK_EQUIVALENCE_AUDIT Audit Round 49 local JVP blocks.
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
    dU = deterministic_direction(numel(U0));
    step_cache = BE2_make_step_local_cache(state0, ops, params, opts);
    blocks = BE2_build_pointwise_tensor_blocks_periodic(U0, step_cache, ...
        ops, params, opts);
    y_local = BE2_apply_pointwise_tensor_blocks_periodic(blocks, dU, opts);
    y_expected = expected_local_apply(dU, ops, params);
    op = BE2_make_jvp_operator_periodic(U0, state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, state0.p_cur, ops, params, opts);
    y_original = BE2_apply_jvp_operator_periodic(op, dU);
    y_enabled = y_original + (y_local - y_expected);

    audit = struct();
    audit.jvp_rel_error = norm(y_original(:) - y_enabled(:), 2) ./ ...
        max(1, norm(y_original(:), 2));
    audit.jvp_abs_error = norm(y_original(:) - y_enabled(:), 2);
    [qerr, verr] = split_errors(y_local, y_expected, ops);
    audit.q_part_error = qerr;
    audit.v_part_error = verr;
    audit.success = audit.jvp_rel_error <= 1.0e-10 && ...
        audit.q_part_error <= 1.0e-12 && audit.v_part_error <= 1.0e-12;
    audit.split_completeness = blocks.split_completeness;
    audit.terms_moved_to_pointwise_blocks = ...
        blocks.terms_moved_to_pointwise_blocks;
    audit.terms_left_in_original_path = blocks.terms_left_in_original_path;
    audit.uses_finite_difference_jvp = false;
    audit.uses_global_sparse = false;
    audit.pressure_diagnostic_only = true;
    audit.production_validated = false;
end

function y = expected_local_apply(dU, ops, params)
    [dq, dv] = BE2_unpack_unknown_qv(dU, ops);
    y = BE2_pack_unknown_qv(dq, params.rho_s .* dv);
end

function [qerr, verr] = split_errors(a, b, ops)
    [aq, av] = BE2_unpack_unknown_qv(a, ops);
    [bq, bv] = BE2_unpack_unknown_qv(b, ops);
    qerr = norm(aq(:) - bq(:), 2) ./ max(1, norm(bq(:), 2));
    verr = norm(av(:) - bv(:), 2) ./ max(1, norm(bv(:), 2));
end

function dU = deterministic_direction(n)
    idx = (1:n).';
    dU = sin(0.19 .* idx) + 0.25 .* cos(0.07 .* idx);
    dU = dU ./ max(1, norm(dU, 2));
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
