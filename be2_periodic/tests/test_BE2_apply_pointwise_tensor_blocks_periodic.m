function diag = test_BE2_apply_pointwise_tensor_blocks_periodic()
%TEST_BE2_APPLY_POINTWISE_TENSOR_BLOCKS_PERIODIC Local apply smoke.
    [U0, step_cache, ops, params, opts] = make_case();
    blocks = BE2_build_pointwise_tensor_blocks_periodic(U0, step_cache, ...
        ops, params, opts);
    dU = deterministic_direction(numel(U0));
    y = BE2_apply_pointwise_tensor_blocks_periodic(blocks, dU, opts);
    if numel(y) ~= numel(dU) || any(~isfinite(y(:))) || ...
            blocks.uses_global_sparse
        error('test_BE2_apply_pointwise_tensor_blocks_periodic:Failed', ...
            'pointwise block apply failed.');
    end
    diag = struct('output_length', numel(y), ...
        'uses_global_sparse', blocks.uses_global_sparse);
end

function [U0, step_cache, ops, params, opts] = make_case()
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4));
    ops = BE2_periodic_operators(4, 4, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    step_cache = BE2_make_step_local_cache(state0, ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
end

function dU = deterministic_direction(n)
    idx = (1:n).';
    dU = sin(0.17 .* idx) + 0.2 .* cos(0.11 .* idx);
    dU = dU ./ max(1, norm(dU, 2));
end
