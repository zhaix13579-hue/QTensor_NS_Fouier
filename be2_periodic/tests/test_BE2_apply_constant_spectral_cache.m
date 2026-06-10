function diag = test_BE2_apply_constant_spectral_cache()
%TEST_BE2_APPLY_CONSTANT_SPECTRAL_CACHE Round 47 constant cache smoke.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'use_constant_spectral_cache', true));
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    cache = BE2_apply_constant_spectral_cache(ops, params, opts);
    required = {'enabled', 'cache_version', 'invalidation_fields', ...
        'grid', 'spectral', 'projection', 'cacheable_items', ...
        'excluded_items', 'contains_solution_state'};
    require_fields(cache, required);
    if ~cache.enabled || cache.contains_solution_state || ...
            isfield(cache, 'closure') || isfield(cache, 'mobility') || ...
            ~all(ismember(["Nx", "Ny", "Lx", "Ly", "dt", "rho_s"], ...
            cache.invalidation_fields)) || any(~isfinite(cache.spectral.K2(:)))
        error('test_BE2_apply_constant_spectral_cache:Failed', ...
            'constant spectral cache is invalid.');
    end

    diag = struct();
    diag.enabled = cache.enabled;
    diag.cacheable_count = numel(cache.cacheable_items);
    diag.invalidation_field_count = numel(cache.invalidation_fields);
    diag.contains_solution_state = cache.contains_solution_state;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_apply_constant_spectral_cache:MissingField', ...
                'missing %s.', names{k});
        end
    end
end
