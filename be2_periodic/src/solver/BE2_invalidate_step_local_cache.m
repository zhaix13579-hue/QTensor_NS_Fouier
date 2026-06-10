function cache = BE2_invalidate_step_local_cache(cache, reason)
%BE2_INVALIDATE_STEP_LOCAL_CACHE Mark a step-local cache invalid.
    if nargin < 1 || isempty(cache)
        cache = struct();
    end
    if nargin < 2 || isempty(reason)
        reason = "manual_invalidation";
    end
    cache.valid = false;
    cache.invalidated_reason = string(reason);
end
