function ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts)
%BE2_MAKE_Q_RESIDUAL_CONTEXT_PERIODIC Build frozen data for Q residual.
%   The default policy keeps qbar_raw for transport and mu_minus, while
%   closure/mobility is built from the Q_epsilon-projected qbar.
    if nargin < 6 || isempty(params)
        params = struct();
    end
    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(q_cur, q_prev, v_cur, v_prev, ops);
    if (opts.use_step_local_closure_cache || opts.use_step_local_derivative_cache) && ...
            isfield(opts, 'step_local_cache') && ...
            isstruct(opts.step_local_cache) && ...
            isfield(opts.step_local_cache, 'valid') && ...
            opts.step_local_cache.valid && ...
            isfield(opts.step_local_cache, 'ctx')
        ctx = opts.step_local_cache.ctx;
        return;
    end
    prof = BE2_periodic_profile_context(opts);

    [qbar_raw, qbar_info] = BE2_compute_qbar(q_cur, q_prev, opts);
    [vbar, vbar_info] = BE2_compute_vbar(v_cur, v_prev, opts);
    closure_fun = @() BE2_closure_from_qbar_periodic(qbar_raw, params, opts);
    closure_fun = BE2_profiled_closure_wrapper(closure_fun, prof, opts);
    closure = closure_fun();

    if opts.use_projected_qbar_everywhere
        q_for_explicit = closure.qbar_proj;
        qbar_policy = 'projected';
    else
        q_for_explicit = qbar_raw;
        qbar_policy = 'raw';
    end

    [qbar_x, qbar_y] = BE2_periodic_derivatives(q_for_explicit, ops);
    mu_minus_bar = BE2_mu_minus(q_for_explicit, ops, params, opts);

    ctx = struct();
    ctx.qbar_raw = qbar_raw;
    ctx.vbar = vbar;
    ctx.v_cur = v_cur;
    ctx.closure = closure;
    ctx.qbar_proj = closure.qbar_proj;
    ctx.proj_info = closure.proj_info;
    ctx.mu_minus_bar = mu_minus_bar;
    ctx.grad_qbar = struct('dx', qbar_x, 'dy', qbar_y);

    ctx.context_info = struct();
    ctx.context_info.qbar_info = qbar_info;
    ctx.context_info.vbar_info = vbar_info;
    ctx.context_info.use_projected_qbar_everywhere = opts.use_projected_qbar_everywhere;
    ctx.context_info.qbar_explicit_policy = qbar_policy;
    ctx.context_info.qbar_raw_norm = norm(qbar_raw(:), 2);
    ctx.context_info.qbar_proj_minus_raw_norm = norm(closure.qbar_proj(:) - qbar_raw(:), 2);
    ctx.context_info.vbar_norm = norm(vbar(:), 2);
end

function validate_inputs(q_cur, q_prev, v_cur, v_prev, ops)
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_make_Q_residual_context_periodic:InvalidQCur', 'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_make_Q_residual_context_periodic:InvalidQPrev', 'q_prev must match q_cur size.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_make_Q_residual_context_periodic:InvalidVCur', 'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_make_Q_residual_context_periodic:InvalidVPrev', 'v_prev must match v_cur size.');
    end
end
