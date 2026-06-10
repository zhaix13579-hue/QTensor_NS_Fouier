function [JdU, jvp_terms] = BE2_jvp_residual_coupled_second_order_periodic( ...
    U_base_vec, dU_vec, q_cur, q_prev, v_cur, v_prev, ~, ops, params, opts)
%BE2_JVP_RESIDUAL_COUPLED_SECOND_ORDER_PERIODIC Frozen-context coupled JVP.
%   Computes D R(U_base)[dU] for U=[q_new,v_tilde_new], with history fields
%   and the residual context frozen for the current time step.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_vectors(U_base_vec, dU_vec, ops);

    if opts.use_gmres_shape_buffers && isfield(opts, 'gmres_shape_buffers')
        buffer_opts = opts;
        buffer_opts.use_shape_only_buffers = true;
        [q_new, v_tilde_new] = BE2_unpack_unknown_qv_buffered( ...
            U_base_vec, ops, opts.gmres_shape_buffers, buffer_opts);
        [dq_new, dv_tilde_new] = BE2_unpack_unknown_qv_buffered( ...
            dU_vec, ops, opts.gmres_shape_buffers, buffer_opts);
    else
        [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_base_vec, ops);
        [dq_new, dv_tilde_new] = BE2_unpack_unknown_qv(dU_vec, ops);
    end
    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);

    [JRQ, termsQ] = BE2_jvp_residual_Q_second_order_periodic( ...
        q_new, v_tilde_new, dq_new, dv_tilde_new, q_cur, ctx, ops, params, opts);
    [JRv, termsV] = BE2_jvp_residual_momentum_second_order_periodic( ...
        v_tilde_new, q_new, dv_tilde_new, dq_new, q_cur, ctx, ops, params, opts);

    if opts.use_gmres_shape_buffers && isfield(opts, 'gmres_shape_buffers')
        buffer_opts = opts;
        buffer_opts.use_shape_only_buffers = true;
        JdU = BE2_pack_unknown_qv_buffered(JRQ, JRv, ...
            opts.gmres_shape_buffers, buffer_opts);
    else
        JdU = BE2_pack_unknown_qv(JRQ, JRv);
    end

    if nargout > 1
        jvp_terms = struct();
        jvp_terms.ctx = ctx;
        jvp_terms.Q = termsQ;
        jvp_terms.V = termsV;
        jvp_terms.JRQ_norm = norm(JRQ(:), 2);
        jvp_terms.JRv_norm = norm(JRv(:), 2);
        jvp_terms.JdU_norm = norm(JdU(:), 2);
    end
end

function validate_vectors(U_base_vec, dU_vec, ops)
    expected = 8 * ops.Nx * ops.Ny;
    if ~isvector(U_base_vec) || numel(U_base_vec) ~= expected
        error('BE2_jvp_residual_coupled_second_order_periodic:InvalidUBase', ...
            'U_base_vec must have length 8*Nx*Ny.');
    end
    if ~isvector(dU_vec) || numel(dU_vec) ~= expected
        error('BE2_jvp_residual_coupled_second_order_periodic:InvalidDU', ...
            'dU_vec must have length 8*Nx*Ny.');
    end
end
