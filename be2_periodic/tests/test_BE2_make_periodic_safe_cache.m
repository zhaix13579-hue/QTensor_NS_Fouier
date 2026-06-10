function diag = test_BE2_make_periodic_safe_cache()
%TEST_BE2_MAKE_PERIODIC_SAFE_CACHE Round 46 safe cache prototype.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4));
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    cache = BE2_make_periodic_safe_cache(ops, params, opts);
    if cache.enabled || cache.preallocation_enabled || ...
            opts.use_safe_cache || opts.use_preallocation_buffers || ...
            cache.contains_state_dependent_data
        error('test_BE2_make_periodic_safe_cache:BadDefault', ...
            'cache defaults or state-dependence flags are invalid.');
    end
    if ~isfield(cache, 'spectral') || ~isfield(cache.spectral, 'K2') || ...
            ~isfield(cache, 'projection') || isfield(cache, 'closure') || ...
            isfield(cache, 'mobility') || isfield(cache, 'chemical_potential')
        error('test_BE2_make_periodic_safe_cache:BadFields', ...
            'cache fields are missing or unsafe.');
    end

    cache_on = BE2_make_periodic_safe_cache(ops, params, struct( ...
        'use_safe_cache', true, 'use_preallocation_buffers', true));
    if ~cache_on.enabled || ~cache_on.preallocation_enabled || ...
            ~isfield(cache_on.shape_only_buffers, 'unknown')
        error('test_BE2_make_periodic_safe_cache:BadEnabledCache', ...
            'enabled cache did not build shape-only buffers.');
    end

    diag = struct();
    diag.default_use_safe_cache = opts.use_safe_cache;
    diag.default_use_preallocation_buffers = opts.use_preallocation_buffers;
    diag.cacheable_count = numel(cache.cacheable_items);
    diag.contains_state_dependent_data = cache.contains_state_dependent_data;
end
