function design = BE2_newton_local_cache_design(opts)
%BE2_NEWTON_LOCAL_CACHE_DESIGN Newton-local JVP coefficient cache design.
    if nargin < 1 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    design = struct();
    design.cache_scope = "newton_linearization";
    design.invalidates_when = ["U_base changes", ...
        "Newton proposal is accepted", "linearization parameters change"];
    design.candidates = ["pointwise local tensor coefficient blocks", ...
        "local reaction block approximations", ...
        "linearized mobility coefficients", ...
        "state-dependent residual context"];
    design.reuse_sites = ["multiple GMRES operator calls", ...
        "P0 block-Jacobi setup", "JVP pointwise block apply"];
    design.safe_to_cache = true;
    design.risks = ["stale Newton-local coefficients", ...
        "confusing approximate preconditioner blocks with exact JVP"];
    design.recommendation = "precompute_newton_local";
    design.production_default = false;
end
