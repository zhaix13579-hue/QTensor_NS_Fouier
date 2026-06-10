function hash = BE2_step_local_cache_dependency_hash(state_old, ops, params, opts)
%BE2_STEP_LOCAL_CACHE_DEPENDENCY_HASH Hash step-local cache dependencies.
%   This fingerprint is deliberately step-local: q history, v history,
%   pressure, grid, dt/params, and qbar projection settings are included.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    params = BE2_default_params(params);
    validate_state(state_old, ops);

    names = {'dt', 'rho_s', 'eta', 'c', 'zeta', 'I22', 'm0', ...
        'c02', 'c21', 'c22', 'c24'};
    vals = [ops.Nx, ops.Ny, ops.Lx, ops.Ly, ...
        norm(state_old.q_prev(:), 2), norm(state_old.q_cur(:), 2), ...
        norm(state_old.v_prev(:), 2), norm(state_old.v_cur(:), 2), ...
        norm(state_old.p_cur(:), 2), sum(state_old.q_prev(:)), ...
        sum(state_old.q_cur(:)), sum(state_old.v_prev(:)), ...
        sum(state_old.v_cur(:)), sum(state_old.p_cur(:)), ...
        double(opts.epsilon_projection)];
    for k = 1:numel(names)
        if isfield(params, names{k})
            vals(end + 1) = double(params.(names{k})); %#ok<AGROW>
        end
    end
    hash = "round49_" + string(sprintf('%.17g_', vals));
end

function validate_state(state_old, ops)
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur'};
    for k = 1:numel(required)
        if ~isstruct(state_old) || ~isfield(state_old, required{k})
            error('BE2_step_local_cache_dependency_hash:MissingStateField', ...
                'state_old.%s is required.', required{k});
        end
    end
    if ~isequal(size(state_old.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state_old.q_prev), [ops.Ny, ops.Nx, 5])
        error('BE2_step_local_cache_dependency_hash:InvalidQ', ...
            'q fields must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state_old.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state_old.v_prev), [ops.Ny, ops.Nx, 3])
        error('BE2_step_local_cache_dependency_hash:InvalidV', ...
            'v fields must be Ny-by-Nx-by-3.');
    end
end
