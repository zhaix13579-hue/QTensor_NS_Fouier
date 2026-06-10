function op = BE2_make_full_continuous_forced_jvp_operator( ...
    U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing_mid, ops, params, opts)
%BE2_MAKE_FULL_CONTINUOUS_FORCED_JVP_OPERATOR Full forced residual with analytic JVP.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing_mid, ops);

    [R_base, forced_terms] = BE2_residual_coupled_full_continuous_forced_experiment( ...
        U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing_mid, ...
        ops, params, opts);

    U_base = U_base(:);
    ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ...
        ops, params, opts);

    op = struct();
    op.apply = @(dU) BE2_jvp_residual_coupled_second_order_periodic( ...
        U_base, dU, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    op.size = [numel(U_base), numel(U_base)];
    op.U_base_vec = U_base;
    op.R_base = R_base(:);
    op.R_base_norm = norm(R_base(:), 2);
    op.forcing_mid = forcing_mid;
    op.forced_terms = forced_terms;
    op.ctx = ctx;
    op.q_cur = q_cur;
    op.q_prev = q_prev;
    op.v_cur = v_cur;
    op.v_prev = v_prev;
    op.p_cur = p_cur;
    op.ops = ops;
    op.params = params;
    op.opts = opts;
    op.experiment_only = true;
    op.used_analytic_jvp = true;
end

function validate_inputs(U_base, q_cur, q_prev, v_cur, v_prev, p_cur, forcing_mid, ops)
    if ~isvector(U_base) || numel(U_base) ~= 8 * ops.Nx * ops.Ny
        error('BE2_make_full_continuous_forced_jvp_operator:InvalidUBase', ...
            'U_base must have length 8*Nx*Ny.');
    end
    if ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5]) || ~isequal(size(q_prev), size(q_cur))
        error('BE2_make_full_continuous_forced_jvp_operator:InvalidQHistory', ...
            'q history must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3]) || ~isequal(size(v_prev), size(v_cur))
        error('BE2_make_full_continuous_forced_jvp_operator:InvalidVHistory', ...
            'v history must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(p_cur), [ops.Ny, ops.Nx])
        error('BE2_make_full_continuous_forced_jvp_operator:InvalidPressure', ...
            'p_cur must be Ny-by-Nx.');
    end
    if ~isstruct(forcing_mid) || ~isfield(forcing_mid, 'f_Q') || ...
            ~isfield(forcing_mid, 'f_v')
        error('BE2_make_full_continuous_forced_jvp_operator:InvalidForcing', ...
            'forcing_mid must contain f_Q and f_v.');
    end
end
