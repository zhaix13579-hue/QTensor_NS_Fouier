function diag = test_BE2_audit_spectral_operator_reuse()
%TEST_BE2_AUDIT_SPECTRAL_OPERATOR_REUSE Round 46 spectral reuse audit.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    reuse = BE2_audit_spectral_operator_reuse(ops, struct());
    legal = ["safe_to_cache_constant_spectral_operators", ...
        "cache_requires_more_dependency_audit", ...
        "not_safe_to_cache_currently", "unresolved"];
    if isempty(reuse.cacheable_items) || isempty(reuse.non_cacheable_items) || ...
            isempty(reuse.state_dependent_items) || ...
            ~any(reuse.recommendation == legal)
        error('test_BE2_audit_spectral_operator_reuse:Failed', ...
            'spectral reuse audit fields are invalid.');
    end
    text = lower(join(reuse.state_dependent_items(:)', " "));
    safe_text = lower(join(reuse.cacheable_items(:)', " "));
    if contains(safe_text, "closure") || contains(safe_text, "mobility") || ...
            ~contains(text, "closure")
        error('test_BE2_audit_spectral_operator_reuse:UnsafeCacheable', ...
            'state-dependent items were classified incorrectly.');
    end

    diag = struct();
    diag.cacheable_count = numel(reuse.cacheable_items);
    diag.non_cacheable_count = numel(reuse.non_cacheable_items);
    diag.recommendation = reuse.recommendation;
end
