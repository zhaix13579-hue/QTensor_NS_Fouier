function diag = test_BE2_apply_pointwise_tensor_blocks_expanded_periodic()
%TEST_BE2_APPLY_POINTWISE_TENSOR_BLOCKS_EXPANDED_PERIODIC Apply smoke.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4));
    ops = BE2_periodic_operators(4, 4, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    cache = BE2_make_step_local_cache(state0, ops, params, opts);
    opts.round51_q_cur = state0.q_cur;
    blocks = BE2_build_pointwise_tensor_blocks_expanded_periodic( ...
        U0, cache, ops, params, opts);
    dU = sin((1:numel(U0)).');
    yv = BE2_apply_pointwise_tensor_blocks_expanded_periodic(blocks, dU, ...
        struct('pointwise_apply_mode', "vectorized"));
    yl = BE2_apply_pointwise_tensor_blocks_expanded_periodic(blocks, dU, ...
        struct('pointwise_apply_mode', "loop"));
    err = norm(yv(:) - yl(:), 2);
    bad_failed = false;
    try
        BE2_apply_pointwise_tensor_blocks_expanded_periodic(blocks, dU(1:end-1));
    catch
        bad_failed = true;
    end
    if err > 1.0e-12 || ~bad_failed
        error('test_BE2_apply_pointwise_tensor_blocks_expanded_periodic:Failed', ...
            'expanded pointwise apply failed.');
    end
    diag = struct('loop_vectorized_error', err, 'bad_dimension_rejected', ...
        bad_failed);
end
