function cases = BE2_round49_optimization_cases(combined_flags)
%BE2_ROUND49_OPTIMIZATION_CASES Canonical Round 49 benchmark cases.
    if nargin < 1 || isempty(combined_flags)
        combined_flags = ["closure_parfor", "step_local_closure_cache", ...
            "step_local_derivative_cache", "newton_local_jvp_cache", ...
            "pointwise_tensor_block_jvp", "gmres_shape_buffers"];
    end
    cases = struct('name', {}, 'flags', {});
    cases(end + 1).name = "baseline";
    cases(end).flags = strings(0, 1);
    cases(end + 1).name = "closure_parfor_only";
    cases(end).flags = "closure_parfor";
    cases(end + 1).name = "step_local_cache_only";
    cases(end).flags = ["step_local_closure_cache", ...
        "step_local_derivative_cache"];
    cases(end + 1).name = "newton_local_jvp_cache_only";
    cases(end).flags = "newton_local_jvp_cache";
    cases(end + 1).name = "pointwise_block_jvp_only";
    cases(end).flags = "pointwise_tensor_block_jvp";
    cases(end + 1).name = "gmres_shape_buffers_only";
    cases(end).flags = "gmres_shape_buffers";
    cases(end + 1).name = "combined_safe_flags";
    cases(end).flags = combined_flags(:).';
end
