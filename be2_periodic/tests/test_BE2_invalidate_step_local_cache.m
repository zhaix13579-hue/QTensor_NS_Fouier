function diag = test_BE2_invalidate_step_local_cache()
%TEST_BE2_INVALIDATE_STEP_LOCAL_CACHE Manual invalidation.
    cache = struct('valid', true);
    out = BE2_invalidate_step_local_cache(cache, "step_completed");
    if out.valid || string(out.invalidated_reason) ~= "step_completed"
        error('test_BE2_invalidate_step_local_cache:Failed', ...
            'step-local cache invalidation failed.');
    end
    diag = struct('valid_after_invalidation', out.valid, ...
        'reason', out.invalidated_reason);
end
