function reuse = BE2_audit_spectral_operator_reuse(ops, opts)
%BE2_AUDIT_SPECTRAL_OPERATOR_REUSE Classify constant periodic operators.
    if nargin < 1 || isempty(ops)
        if nargin < 2 || isempty(opts)
            opts = struct();
        end
        opts = BE2_make_periodic_solver_options(opts);
        ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);

    required = {'kx', 'ky', 'KX', 'KY', 'K2', 'dx', 'dy', 'x', 'y'};
    has_required = true;
    for k = 1:numel(required)
        has_required = has_required && isfield(ops, required{k});
    end

    reuse = struct();
    reuse.grid_size = [ops.Nx, ops.Ny];
    reuse.cache_dependencies = ["Nx", "Ny", "Lx", "Ly"];
    reuse.cacheable_items = ["kx", "ky", "KX", "KY", "K2", ...
        "dx", "dy", "x", "y", "derivative_multipliers", ...
        "poisson_inverse_multiplier", "projection_multipliers"];
    reuse.non_cacheable_items = ["closure_results_depending_on_qbar", ...
        "chemical_potential_depending_on_q", "mobility_depending_on_q", ...
        "N_depending_on_q", "M4_depending_on_q", "Q4_depending_on_q", ...
        "Newton_or_JVP_result_vectors", "GMRES_Krylov_vectors", ...
        "line_search_candidate_states"];
    reuse.state_dependent_items = reuse.non_cacheable_items(1:6);
    reuse.safety_notes = [ ...
        "constant spectral arrays are grid-parameter dependent only", ...
        "state-dependent closure and mobility objects are not cache-safe", ...
        "safe cache must be invalidated if Nx, Ny, Lx, or Ly changes"];
    reuse.uses_dt_dependent_projection_scale = isfield(opts, 'dt');
    if has_required
        reuse.recommendation = ...
            "safe_to_cache_constant_spectral_operators";
    else
        reuse.recommendation = "cache_requires_more_dependency_audit";
    end
    reuse.production_validated = false;
    reuse.pressure_diagnostic_only = true;
end
