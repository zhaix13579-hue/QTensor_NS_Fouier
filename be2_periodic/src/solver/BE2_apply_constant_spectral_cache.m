function cache = BE2_apply_constant_spectral_cache(ops, params, opts)
%BE2_APPLY_CONSTANT_SPECTRAL_CACHE Unified access to constant spectral data.
%   The cache is state independent and contains only grid/spectral constants.
    if nargin < 2 || isempty(params)
        params = struct();
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_ops(ops);

    base = BE2_make_periodic_safe_cache(ops, params, opts);
    cache = struct();
    cache.enabled = logical(opts.use_constant_spectral_cache);
    cache.cache_version = "round47_constant_spectral_cache_v1";
    cache.invalidation_fields = ["Nx", "Ny", "Lx", "Ly", "dt", "rho_s"];
    cache.grid = base.grid;
    cache.spectral = base.spectral;
    cache.projection = base.projection;
    cache.cacheable_items = ["kx", "ky", "KX", "KY", "K2", ...
        "dx", "dy", "x", "y", "derivative_multipliers", ...
        "poisson_inverse_multiplier", "projection_multipliers", ...
        "grid_metadata"];
    cache.excluded_items = ["closure_qbar_dependent", ...
        "chemical_potential_q_dependent", "mobility_q_dependent", ...
        "N_M4_Q4_q_dependent", "Newton_or_JVP_result_vectors", ...
        "GMRES_Krylov_vectors", "line_search_candidate_states"];
    cache.contains_solution_state = false;
    cache.production_validated = false;
    cache.pressure_diagnostic_only = true;
end

function validate_ops(ops)
    required = {'Nx', 'Ny', 'Lx', 'Ly', 'kx', 'ky', 'KX', 'KY', 'K2'};
    for k = 1:numel(required)
        if ~isstruct(ops) || ~isfield(ops, required{k})
            error('BE2_apply_constant_spectral_cache:InvalidOps', ...
                'ops.%s is required.', required{k});
        end
    end
end
