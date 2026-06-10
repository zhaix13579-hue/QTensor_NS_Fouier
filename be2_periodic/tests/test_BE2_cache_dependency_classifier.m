function diag = test_BE2_cache_dependency_classifier()
%TEST_BE2_CACHE_DEPENDENCY_CLASSIFIER Round 48 cache classifier.
    global_case = BE2_cache_dependency_classifier("FFT wave-number arrays");
    step_case = BE2_cache_dependency_classifier("closure blocks from qbar");
    newton_case = BE2_cache_dependency_classifier("pointwise JVP local tensor coefficient");
    gmres_case = BE2_cache_dependency_classifier("GMRES direction buffer");
    if global_case.dependency_level ~= "global_run_constant" || ...
            step_case.recommendation ~= "precompute_step_local" || ...
            newton_case.recommendation ~= "precompute_newton_local" || ...
            gmres_case.recommendation ~= "use_shape_buffer_only"
        error('test_BE2_cache_dependency_classifier:Failed', ...
            'cache dependency classifier failed.');
    end

    diag = struct();
    diag.global_recommendation = global_case.recommendation;
    diag.step_recommendation = step_case.recommendation;
    diag.newton_recommendation = newton_case.recommendation;
    diag.gmres_recommendation = gmres_case.recommendation;
end
