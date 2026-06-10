function cache = BE2_update_step_local_cache(cache, state_old, ops, params, opts)
%BE2_UPDATE_STEP_LOCAL_CACHE Reuse or rebuild a step-local cache.
    if nargin < 1 || isempty(cache)
        cache = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    params = BE2_default_params(params);
    current_hash = BE2_step_local_cache_dependency_hash( ...
        state_old, ops, params, opts);
    if isstruct(cache) && isfield(cache, 'valid') && cache.valid && ...
            isfield(cache, 'dependency_hash') && ...
            string(cache.dependency_hash) == string(current_hash)
        cache.reused = true;
        cache.invalidated_reason = "";
        return;
    end
    fresh = BE2_make_step_local_cache(state_old, ops, params, opts);
    if isstruct(cache) && isfield(cache, 'rebuild_count')
        fresh.rebuild_count = cache.rebuild_count + 1;
    end
    if isstruct(cache) && isfield(cache, 'dependency_hash')
        fresh.previous_dependency_hash = cache.dependency_hash;
        fresh.invalidated_reason = "dependency_changed";
    end
    cache = fresh;
end
