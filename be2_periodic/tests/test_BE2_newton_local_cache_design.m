function diag = test_BE2_newton_local_cache_design()
%TEST_BE2_NEWTON_LOCAL_CACHE_DESIGN Round 48 Newton-local cache design.
    design = BE2_newton_local_cache_design(struct());
    if design.cache_scope ~= "newton_linearization" || ...
            ~design.safe_to_cache || ...
            design.recommendation ~= "precompute_newton_local" || ...
            design.production_default
        error('test_BE2_newton_local_cache_design:Failed', ...
            'Newton-local cache design failed.');
    end

    diag = struct();
    diag.candidate_count = numel(design.candidates);
    diag.recommendation = design.recommendation;
    diag.production_default = design.production_default;
end
