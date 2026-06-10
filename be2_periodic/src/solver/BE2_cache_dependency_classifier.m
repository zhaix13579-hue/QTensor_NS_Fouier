function out = BE2_cache_dependency_classifier(item)
%BE2_CACHE_DEPENDENCY_CLASSIFIER Classify cache scope for Round 48.
    if nargin < 1 || isempty(item)
        item = "";
    end
    name = lower(string(item));
    out = struct();
    out.item_name = string(item);

    if contains_any(name, ["wave", "multiplier", "poisson", "grid", ...
            "projection multiplier", "constant mass"])
        out.dependency_level = "global_run_constant";
        out.cache_scope = "run";
        out.safe_to_cache = true;
        out.recommendation = "cache_now_safe";
    elseif contains_any(name, ["qbar", "closure block", "old-state", ...
            "old state", "forcing", "midpoint"])
        out.dependency_level = "step_local";
        out.cache_scope = "time_step";
        out.safe_to_cache = true;
        out.recommendation = "precompute_step_local";
    elseif contains_any(name, ["newton", "linearized", ...
            "pointwise jvp", "local tensor coefficient", "block jacobi"])
        out.dependency_level = "newton_linearization";
        out.cache_scope = "newton_iteration";
        out.safe_to_cache = true;
        out.recommendation = "precompute_newton_local";
    elseif contains_any(name, ["direction", "du", "temporary", ...
            "packed output", "buffer"])
        out.dependency_level = "gmres_matvec_variable";
        out.cache_scope = "shape_only";
        out.safe_to_cache = true;
        out.recommendation = "use_shape_buffer_only";
    else
        out.dependency_level = "unresolved";
        out.cache_scope = "unresolved";
        out.safe_to_cache = false;
        out.recommendation = "unresolved";
    end
end

function tf = contains_any(txt, keys)
    tf = false;
    for k = 1:numel(keys)
        if contains(txt, keys(k))
            tf = true;
            return;
        end
    end
end
