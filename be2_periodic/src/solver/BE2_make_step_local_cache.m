function cache = BE2_make_step_local_cache(state_old, ops, params, opts)
%BE2_MAKE_STEP_LOCAL_CACHE Build exact step-local context cache.
%   The cache is valid only for the supplied history state, grid, params, and
%   qbar. It stores existing residual/JVP context data without changing math.
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    params = BE2_default_params(params);
    validate_state(state_old, ops);

    context_opts = opts;
    context_opts.use_step_local_closure_cache = false;
    context_opts.use_step_local_derivative_cache = false;
    if isfield(context_opts, 'step_local_cache')
        context_opts = rmfield(context_opts, 'step_local_cache');
    end
    ctx = BE2_make_Q_residual_context_periodic(state_old.q_cur, ...
        state_old.q_prev, state_old.v_cur, state_old.v_prev, ops, params, ...
        context_opts);

    cache = struct();
    cache.valid = true;
    cache.scope = "step_local";
    cache.dependency_hash = BE2_step_local_cache_dependency_hash( ...
        state_old, ops, params, opts);
    cache.invalidation_rule = ...
        "invalidate when qbar, history state, grid, dt, or params change";
    cache.qbar = ctx.qbar_raw;
    cache.qbar_projection_info = ctx.proj_info;
    cache.closure = normalize_closure(ctx.closure);
    cache.q_margin = BE2_q_margin_diagnostics(state_old.q_cur, opts);
    cache.qbar_derivatives = ctx.grad_qbar;
    cache.old_state_derivatives = old_state_derivatives(state_old, ops);
    cache.forcing_midpoint_if_present = [];
    cache.ctx = ctx;
    cache.reused = false;
    cache.rebuild_count = 1;
    cache.invalidated_reason = "";
    cache.pressure_diagnostic_only = true;
    cache.production_validated = false;
end

function closure = normalize_closure(closure)
    if isfield(closure, 'N') && ~isfield(closure, 'm4P')
        closure.m4P = closure.N;
    end
    if isfield(closure, 'N') && ~isfield(closure, 'B')
        closure.B = closure.N;
    end
    if (~isfield(closure, 'Q4') || ~any(isfinite(closure.Q4(:)))) && ...
            isfield(closure, 'M4') && any(isfinite(closure.M4(:)))
        closure.Q4 = closure.M4;
    elseif ~isfield(closure, 'Q4')
        closure.Q4 = NaN(size(closure.M));
    end
    if ~isfield(closure, 'eigen_data')
        closure.eigen_data = struct();
    end
end

function deriv = old_state_derivatives(state_old, ops)
    [qcur_x, qcur_y] = BE2_periodic_derivatives(state_old.q_cur, ops);
    [vcur_x, vcur_y] = BE2_periodic_derivatives(state_old.v_cur, ops);
    deriv = struct();
    deriv.q_cur_dx = qcur_x;
    deriv.q_cur_dy = qcur_y;
    deriv.v_cur_dx = vcur_x;
    deriv.v_cur_dy = vcur_y;
end

function validate_state(state_old, ops)
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur'};
    for k = 1:numel(required)
        if ~isstruct(state_old) || ~isfield(state_old, required{k})
            error('BE2_make_step_local_cache:MissingStateField', ...
                'state_old.%s is required.', required{k});
        end
    end
    if ~isequal(size(state_old.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state_old.q_prev), [ops.Ny, ops.Nx, 5])
        error('BE2_make_step_local_cache:InvalidQ', ...
            'q fields must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state_old.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state_old.v_prev), [ops.Ny, ops.Nx, 3])
        error('BE2_make_step_local_cache:InvalidV', ...
            'v fields must be Ny-by-Nx-by-3.');
    end
end
