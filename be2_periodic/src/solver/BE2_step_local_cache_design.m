function design = BE2_step_local_cache_design(opts)
%BE2_STEP_LOCAL_CACHE_DESIGN Step-local memory-for-time cache design.
    if nargin < 1 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    design = struct();
    design.cache_scope = "step_local";
    design.invalidates_when = ["qbar changes", "history state changes", ...
        "time step parameters change"];
    design.candidates = ["qbar", "qbar admissibility projection result", ...
        "closure blocks M M_inv m4P Q4 B", "closure eigen data", ...
        "qbar derivatives", "old-state derivatives", ...
        "fixed forcing at midpoint"];
    design.reuse_sites = ["residual evaluations", ...
        "JVP operator construction", "diagnostics"];
    design.safe_to_cache = true;
    design.risks = ["stale qbar closure blocks", ...
        "parameter mismatch", "diagnostic fields accidentally treated as state"];
    design.recommendation = "precompute_step_local";
    design.production_default = false;
end
