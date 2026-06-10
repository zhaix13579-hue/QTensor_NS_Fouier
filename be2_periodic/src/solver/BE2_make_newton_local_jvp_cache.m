function jcache = BE2_make_newton_local_jvp_cache(U_base, step_cache, ops, params, opts)
%BE2_MAKE_NEWTON_LOCAL_JVP_CACHE Build Newton-local JVP metadata cache.
%   The cache stores local coefficient blocks and shape metadata. It never
%   stores JVP(dU), Krylov vectors, or line-search residuals.
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    params = BE2_default_params(params);
    validate_inputs(U_base, ops);
    if nargin < 2 || isempty(step_cache)
        step_cache = struct('dependency_hash', "no_step_cache", ...
            'valid', false);
    end

    blocks = BE2_build_pointwise_tensor_blocks_periodic( ...
        U_base, step_cache, ops, params, opts);
    jcache = struct();
    jcache.valid = true;
    jcache.scope = "newton_linearization";
    jcache.dependency_hash = dependency_hash(U_base, step_cache, ops, params);
    jcache.invalidation_rule = ...
        "invalidate when Newton base state, step cache, grid, dt, or params change";
    jcache.pointwise_blocks = blocks;
    jcache.shape_metadata = struct('Nx', ops.Nx, 'Ny', ops.Ny, ...
        'unknown_length', numel(U_base));
    jcache.cached_jvp_result = [];
    jcache.cached_krylov_vectors = [];
    jcache.cached_line_search_residual = [];
    jcache.reused = false;
    jcache.invalidated_reason = "";
    jcache.pressure_diagnostic_only = true;
    jcache.production_validated = false;
end

function hash = dependency_hash(U_base, step_cache, ops, params)
    vals = [numel(U_base), ops.Nx, ops.Ny, ops.Lx, ops.Ly, ...
        norm(U_base(:), 2), sum(U_base(:)), params.dt, params.rho_s, ...
        params.eta, params.c, params.zeta];
    step_hash = "no_step_hash";
    if isstruct(step_cache) && isfield(step_cache, 'dependency_hash')
        step_hash = string(step_cache.dependency_hash);
    end
    hash = "round49_newton_" + step_hash + "_" + ...
        string(sprintf('%.17g_', vals));
end

function validate_inputs(U_base, ops)
    if ~isvector(U_base) || numel(U_base) ~= 8 * ops.Nx * ops.Ny
        error('BE2_make_newton_local_jvp_cache:InvalidUBase', ...
            'U_base must have length 8*Nx*Ny.');
    end
end
