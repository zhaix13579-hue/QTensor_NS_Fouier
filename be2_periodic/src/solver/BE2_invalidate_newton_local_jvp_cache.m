function jcache = BE2_invalidate_newton_local_jvp_cache(jcache, reason)
%BE2_INVALIDATE_NEWTON_LOCAL_JVP_CACHE Mark Newton-local cache invalid.
    if nargin < 1 || isempty(jcache)
        jcache = struct();
    end
    if nargin < 2 || isempty(reason)
        reason = "manual_invalidation";
    end
    jcache.valid = false;
    jcache.invalidated_reason = string(reason);
end
