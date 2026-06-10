function [R, terms] = BE2_residual_coupled_second_order_periodic( ...
    U_new_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
%BE2_RESIDUAL_COUPLED_SECOND_ORDER_PERIODIC Coupled Q/momentum residual wrapper.
%   This is only a residual assembly wrapper for future nonlinear solvers.
%   It does not implement a stepper, Picard iteration, Newton-GMRES, a JVP,
%   operator splitting, or pressure projection.
%
%   U_new_vec packs [q_new, v_tilde_new] in grid-major interleaved order:
%       [q1,q2,q3,q4,q5,v1,v2,v3].
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U_new_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops);

    [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_new_vec, ops);

    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    [RQ, termsQ] = BE2_residual_Q_second_order_periodic( ...
        q_new, v_tilde_new, q_cur, ctx, ops, params, opts);
    [Rv, termsV] = BE2_residual_momentum_second_order_periodic( ...
        v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts);

    R = BE2_pack_unknown_qv(RQ, Rv);

    if nargout > 1
        terms = struct();
        if should_return_full_context(opts)
            terms.ctx = ctx;
        else
            terms.ctx = struct();
            terms.ctx.proj_info = ctx.proj_info;
            terms.ctx.context_info = ctx.context_info;
        end
        terms.Q = termsQ;
        terms.V = termsV;
        terms.RQ_norm = norm(RQ(:), 2);
        terms.Rv_norm = norm(Rv(:), 2);
        terms.R_norm = norm(R(:), 2);
        terms.projection_count = ctx.proj_info.projection_count;
        terms.max_projection_correction = ctx.proj_info.max_correction_inf;
        terms.radau_nq = opts.radau_nq;
    end
end

function tf = should_return_full_context(opts)
    tf = true;
    if isfield(opts, 'return_full_context_terms')
        tf = logical(opts.return_full_context_terms);
    end
end

function validate_inputs(U_new_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops)
    N = ops.Nx * ops.Ny;
    if ~isvector(U_new_vec) || numel(U_new_vec) ~= 8 * N
        error('BE2_residual_coupled_second_order_periodic:InvalidUnknown', ...
            'U_new_vec must be a vector of length 8*Nx*Ny.');
    end
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_residual_coupled_second_order_periodic:InvalidQCur', ...
            'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_residual_coupled_second_order_periodic:InvalidQPrev', ...
            'q_prev must match q_cur.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_coupled_second_order_periodic:InvalidVCur', ...
            'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_residual_coupled_second_order_periodic:InvalidVPrev', ...
            'v_prev must match v_cur.');
    end
    if ~ismatrix(p_cur) || ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_residual_coupled_second_order_periodic:InvalidPressure', ...
            'p_cur must be Ny-by-Nx.');
    end
end
