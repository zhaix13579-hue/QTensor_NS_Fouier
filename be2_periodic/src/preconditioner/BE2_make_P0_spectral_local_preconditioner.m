function prec = BE2_make_P0_spectral_local_preconditioner( ...
        state, step_cache, jcache, ops, params, opts)
%BE2_MAKE_P0_SPECTRAL_LOCAL_PRECONDITIONER Default-off P0 prototype.
%   P0 is an approximate right preconditioner. It does not replace the exact
%   analytic JVP used by GMRES.
    if nargin < 1
        state = [];
    end
    if nargin < 2
        step_cache = [];
    end
    if nargin < 3
        jcache = [];
    end
    if nargin < 5 || isempty(params)
        params = struct();
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_ops(ops);

    alpha_Q = get_value(opts, 'P0_alpha_Q', 1);
    gamma_Q = get_value(opts, 'P0_gamma_Q', max(abs(params.c), eps));
    alpha_v = max(abs(params.rho_s), eps);
    gamma_v = max(abs(params.eta), eps);

    prec = struct();
    prec.type = "P0_block_diagonal_spectral_local_right";
    prec.is_default_off = true;
    prec.right_preconditioned = true;
    prec.uses_exact_jvp = false;
    prec.does_not_replace_exact_jvp = true;
    prec.uses_approximate_inverse = true;
    prec.respects_pressure_projection = true;
    prec.Nx = ops.Nx;
    prec.Ny = ops.Ny;
    prec.KX = ops.KX;
    prec.KY = ops.KY;
    prec.K2 = ops.K2;
    prec.q_denom = alpha_Q + params.dt .* gamma_Q .* ops.K2;
    prec.v_denom = alpha_v + params.dt .* gamma_v .* ops.K2;
    prec.zero_mode_mask = ops.K2 == 0;
    prec.step_cache_dependency_hash = dependency_hash(step_cache);
    prec.jcache_dependency_hash = dependency_hash(jcache);
    prec.has_state = isstruct(state);
    prec.production_validated = false;
    prec.pressure_diagnostic_only = true;
end

function hash = dependency_hash(cache)
    hash = "";
    if isstruct(cache) && isfield(cache, 'dependency_hash')
        hash = string(cache.dependency_hash);
    end
end

function validate_ops(ops)
    required = {'Nx', 'Ny', 'KX', 'KY', 'K2'};
    for k = 1:numel(required)
        if ~isstruct(ops) || ~isfield(ops, required{k})
            error('BE2_make_P0_spectral_local_preconditioner:InvalidOps', ...
                'ops.%s is required.', required{k});
        end
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
