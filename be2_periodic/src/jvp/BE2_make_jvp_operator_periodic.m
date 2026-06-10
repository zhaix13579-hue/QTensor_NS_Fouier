function op = BE2_make_jvp_operator_periodic( ...
    U_base_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
%BE2_MAKE_JVP_OPERATOR_PERIODIC Build matrix-free analytic coupled JVP operator.
%   The returned op.apply(dU) calls the frozen-context analytic JVP.  It does
%   not use residual differencing and does not implement a nonlinear driver.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U_base_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops);
    prof = BE2_periodic_profile_context(opts);

    resfun = @(U) BE2_residual_coupled_second_order_periodic( ...
        U, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    resfun = BE2_profiled_residual_evaluator_wrapper(resfun, prof, opts);
    R_base = resfun(U_base_vec);
    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);

    op = struct();
    op.apply = @(dU) BE2_jvp_residual_coupled_second_order_periodic( ...
        U_base_vec, dU, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    op.size = [numel(U_base_vec), numel(U_base_vec)];
    op.U_base_vec = U_base_vec(:);
    op.R_base = R_base;
    op.R_base_norm = norm(R_base(:), 2);
    op.ctx = ctx;
    op.params_summary = summarize_params(params);
    op.opts_summary = summarize_opts(opts);

    op.q_cur = q_cur;
    op.q_prev = q_prev;
    op.v_cur = v_cur;
    op.v_prev = v_prev;
    op.p_cur = p_cur;
    op.ops = ops;
    op.params = params;
    op.opts = opts;
    if opts.use_gmres_shape_buffers
        op.gmres_shape_buffers = BE2_make_gmres_shape_buffers(ops, opts);
        opts.gmres_shape_buffers = op.gmres_shape_buffers;
        op.opts = opts;
        op.apply = @(dU) BE2_jvp_residual_coupled_second_order_periodic( ...
            U_base_vec, dU, q_cur, q_prev, v_cur, v_prev, p_cur, ops, ...
            params, opts);
    end
    if opts.use_newton_local_jvp_cache || opts.use_pointwise_tensor_block_jvp
        step_cache = struct();
        if isfield(opts, 'step_local_cache')
            step_cache = opts.step_local_cache;
        end
        op.round49_jvp_cache = BE2_make_newton_local_jvp_cache( ...
            U_base_vec, step_cache, ops, params, opts);
    end
    op = BE2_profiled_jvp_operator_wrapper(op, prof, opts);
end

function validate_inputs(U_base_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops)
    if ~isvector(U_base_vec) || numel(U_base_vec) ~= 8 * ops.Nx * ops.Ny
        error('BE2_make_jvp_operator_periodic:InvalidUBase', ...
            'U_base_vec must have length 8*Nx*Ny.');
    end
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_make_jvp_operator_periodic:InvalidQCur', 'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_make_jvp_operator_periodic:InvalidQPrev', 'q_prev must match q_cur.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_make_jvp_operator_periodic:InvalidVCur', 'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_make_jvp_operator_periodic:InvalidVPrev', 'v_prev must match v_cur.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_make_jvp_operator_periodic:InvalidPressure', 'p_cur must be Ny-by-Nx.');
    end
end

function s = summarize_params(params)
    names = {'dt', 'rho_s', 'eta', 'c', 'zeta', 'I22', 'm0', ...
        'c02', 'c21', 'c22', 'c24'};
    s = struct();
    for k = 1:numel(names)
        if isfield(params, names{k})
            s.(names{k}) = params.(names{k});
        end
    end
end

function s = summarize_opts(opts)
    names = {'radau_nq', 'epsilon_projection', 'closure_diagnostics', ...
        'use_projected_qbar_everywhere', 'debug_c24_zero'};
    s = struct();
    for k = 1:numel(names)
        if isfield(opts, names{k})
            s.(names{k}) = opts.(names{k});
        end
    end
end
