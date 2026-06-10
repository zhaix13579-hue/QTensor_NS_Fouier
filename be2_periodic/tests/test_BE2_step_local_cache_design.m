function diag = test_BE2_step_local_cache_design()
%TEST_BE2_STEP_LOCAL_CACHE_DESIGN Round 48 step-local cache design.
    design = BE2_step_local_cache_design(struct());
    if design.cache_scope ~= "step_local" || ~design.safe_to_cache || ...
            design.recommendation ~= "precompute_step_local" || ...
            design.production_default
        error('test_BE2_step_local_cache_design:Failed', ...
            'step-local cache design failed.');
    end

    diag = struct();
    diag.candidate_count = numel(design.candidates);
    diag.recommendation = design.recommendation;
    diag.production_default = design.production_default;
end
