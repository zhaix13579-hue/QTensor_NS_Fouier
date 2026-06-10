function diag = test_BE2_update_step_local_cache()
%TEST_BE2_UPDATE_STEP_LOCAL_CACHE Reuse and invalidation smoke.
    [state0, ops, params, opts] = make_case();
    cache = BE2_make_step_local_cache(state0, ops, params, opts);
    reused = BE2_update_step_local_cache(cache, state0, ops, params, opts);
    if ~reused.reused || reused.rebuild_count ~= cache.rebuild_count
        error('test_BE2_update_step_local_cache:ReuseFailed', ...
            'same dependency should reuse existing cache.');
    end

    changed = state0;
    changed.q_cur(:, :, 1) = changed.q_cur(:, :, 1) + 1.0e-8;
    rebuilt = BE2_update_step_local_cache(cache, changed, ops, params, opts);
    if rebuilt.reused || string(rebuilt.dependency_hash) == ...
            string(cache.dependency_hash)
        error('test_BE2_update_step_local_cache:QbarChangeFailed', ...
            'changed q dependency should rebuild cache.');
    end

    params2 = params;
    params2.dt = params.dt .* 1.1;
    rebuilt2 = BE2_update_step_local_cache(cache, state0, ops, params2, opts);
    if rebuilt2.reused || string(rebuilt2.dependency_hash) == ...
            string(cache.dependency_hash)
        error('test_BE2_update_step_local_cache:ParamChangeFailed', ...
            'changed params should rebuild cache.');
    end
    diag = struct('same_dependency_reused', reused.reused, ...
        'changed_q_rebuilt', ~rebuilt.reused, ...
        'changed_params_rebuilt', ~rebuilt2.reused);
end

function [state0, ops, params, opts] = make_case()
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4));
    ops = BE2_periodic_operators(4, 4, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
end
