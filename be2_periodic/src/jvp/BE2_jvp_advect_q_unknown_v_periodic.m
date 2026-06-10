function Jadv = BE2_jvp_advect_q_unknown_v_periodic(dv, ctx, ops)
%BE2_JVP_ADVECT_Q_UNKNOWN_V_PERIODIC JVP of adv(v_unknown,qbar_raw) in v.
%   qbar_raw and its gradient are frozen in ctx.
    if ndims(dv) ~= 3 || ~isequal(size(dv), [ops.Ny, ops.Nx, 3])
        error('BE2_jvp_advect_q_unknown_v_periodic:InvalidDV', ...
            'dv must be Ny-by-Nx-by-3.');
    end
    if ~isstruct(ctx) || ~isfield(ctx, 'grad_qbar') ...
            || ~isfield(ctx.grad_qbar, 'dx') || ~isfield(ctx.grad_qbar, 'dy')
        error('BE2_jvp_advect_q_unknown_v_periodic:InvalidContext', ...
            'ctx.grad_qbar.dx and ctx.grad_qbar.dy are required.');
    end
    if ~isequal(size(ctx.grad_qbar.dx), [ops.Ny, ops.Nx, 5]) ...
            || ~isequal(size(ctx.grad_qbar.dy), [ops.Ny, ops.Nx, 5])
        error('BE2_jvp_advect_q_unknown_v_periodic:InvalidGradQbar', ...
            'ctx.grad_qbar fields must be Ny-by-Nx-by-5.');
    end

    Jadv = zeros(ops.Ny, ops.Nx, 5);
    for comp = 1:5
        Jadv(:, :, comp) = dv(:, :, 1) .* ctx.grad_qbar.dx(:, :, comp) ...
            + dv(:, :, 2) .* ctx.grad_qbar.dy(:, :, comp);
    end
end
