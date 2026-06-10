function cache = BE2_make_periodic_safe_cache(ops, params, opts)
%BE2_MAKE_PERIODIC_SAFE_CACHE Build a default-off constant operator cache.
%   The cache contains only grid/spectral constants and optional shape-only
%   buffers.  It deliberately excludes all q-dependent closure, mobility, and
%   chemical-potential objects.
    if nargin < 1 || isempty(ops)
        opts0 = struct();
        if nargin >= 3 && ~isempty(opts)
            opts0 = opts;
        end
        opts0 = BE2_make_periodic_solver_options(opts0);
        ops = BE2_periodic_operators(opts0.Nx, opts0.Ny, opts0.Lx, opts0.Ly);
    end
    if nargin < 2 || isempty(params)
        params = struct();
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    cache = struct();
    cache.enabled = logical(opts.use_safe_cache);
    cache.preallocation_enabled = logical(opts.use_preallocation_buffers);
    cache.cache_version = "round46_safe_constant_cache_v1";
    cache.allowed_scope = "constant spectral/grid and shape-only data";
    cache.invalidation_rule = ...
        "invalidate when Nx, Ny, Lx, Ly, dt, or rho_s changes";
    cache.grid = struct('Nx', ops.Nx, 'Ny', ops.Ny, 'Lx', ops.Lx, ...
        'Ly', ops.Ly, 'dx', ops.dx, 'dy', ops.dy, 'x', ops.x, 'y', ops.y);
    cache.spectral = make_spectral_cache(ops);
    cache.projection = make_projection_cache(ops, params);
    cache.preallocation_shapes = struct('q_size', [ops.Ny, ops.Nx, 5], ...
        'v_size', [ops.Ny, ops.Nx, 3], 'p_size', [ops.Ny, ops.Nx], ...
        'unknown_length', 8 * ops.Nx * ops.Ny);
    if cache.preallocation_enabled
        cache.shape_only_buffers = struct( ...
            'unknown', zeros(cache.preallocation_shapes.unknown_length, 1), ...
            'q', zeros(cache.preallocation_shapes.q_size), ...
            'v', zeros(cache.preallocation_shapes.v_size));
    else
        cache.shape_only_buffers = struct();
    end
    cache.cacheable_items = ["FFT wave-number arrays", ...
        "constant spectral derivative multipliers", ...
        "constant projection multipliers", "constant grid-size metadata", ...
        "shape-only packing buffers"];
    cache.forbidden_items_excluded = ["closure results depending on qbar", ...
        "chemical potential depending on q", "mobility depending on q", ...
        "N/M4/Q4 depending on q", "Newton/JVP result vectors", ...
        "GMRES Krylov vectors", "line-search candidate states"];
    cache.contains_state_dependent_data = false;
    cache.production_validated = false;
    cache.pressure_diagnostic_only = true;
end

function spectral = make_spectral_cache(ops)
    spectral = struct();
    spectral.kx = ops.kx;
    spectral.ky = ops.ky;
    spectral.KX = ops.KX;
    spectral.KY = ops.KY;
    spectral.K2 = ops.K2;
    spectral.dx_multiplier = 1i .* ops.KX;
    spectral.dy_multiplier = 1i .* ops.KY;
    spectral.laplacian_multiplier = -ops.K2;
end

function projection = make_projection_cache(ops, params)
    K2_safe = ops.K2;
    K2_safe(1, 1) = 1;
    inverse_laplacian = -1 ./ K2_safe;
    inverse_laplacian(1, 1) = 0;
    projection = struct();
    projection.inverse_laplacian_multiplier = inverse_laplacian;
    projection.gradient_x_multiplier = 1i .* ops.KX;
    projection.gradient_y_multiplier = 1i .* ops.KY;
    projection.velocity_scale = params.dt ./ params.rho_s;
    projection.pressure_scale = 2;
end
