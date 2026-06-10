function err = BE2_full_continuous_forced_error_norms(state_num, t_exact, ops, params, opts)
%BE2_FULL_CONTINUOUS_FORCED_ERROR_NORMS Exact-field errors for full forced smoke.
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_state(state_num, ops);

    exact = BE2_manufactured_qv_solution(t_exact, ops, params, opts);
    dq = state_num.q_cur - exact.q;
    vperr = BE2_manufactured_velocity_error_norms(state_num.v_cur, state_num.p_cur, ...
        exact, ops, params, opts);

    err = struct();
    err.q_l2 = rms_norm(dq);
    err.q_linf = max(abs(dq(:)));
    err.v_l2 = vperr.v_l2;
    err.v_linf = vperr.v_linf;
    err.v1_l2 = vperr.v1_l2;
    err.v2_l2 = vperr.v2_l2;
    err.v3_l2 = vperr.v3_l2;
    err.p_zero_mean_l2 = vperr.p_zero_mean_l2;
    err.p_zero_mean_linf = vperr.p_zero_mean_linf;
    err.gradp_l2 = vperr.gradp_l2;
    err.gradp_linf = vperr.gradp_linf;
    err.div_v_l2 = vperr.div_v_l2;
    err.div_v_linf = vperr.div_v_linf;
    err.combined_qv_l2 = sqrt(err.q_l2.^2 + err.v_l2.^2);
    err.q_margin = BE2_q_margin_diagnostics(state_num.q_cur, opts);

    if isfield(state_num, 'v_tilde_new') && ~isempty(state_num.v_tilde_new)
        v_tilde_exact = exact_vtilde(t_exact, ops, params, opts);
        dvtilde = state_num.v_tilde_new - v_tilde_exact;
        err.vtilde_l2 = rms_norm(dvtilde);
        err.vtilde_linf = max(abs(dvtilde(:)));
    else
        err.vtilde_l2 = NaN;
        err.vtilde_linf = NaN;
    end
end

function v_tilde = exact_vtilde(t_exact, ops, params, opts)
    exact = BE2_manufactured_qv_solution(t_exact, ops, params, opts);
    exact_prev = BE2_manufactured_qv_solution(t_exact - params.dt, ops, params, opts);
    dp = exact.p - exact_prev.p;
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    v_tilde = exact.v;
    v_tilde(:, :, 1) = v_tilde(:, :, 1) + params.dt / (2 * params.rho_s) * dpx;
    v_tilde(:, :, 2) = v_tilde(:, :, 2) + params.dt / (2 * params.rho_s) * dpy;
end

function validate_state(state_num, ops)
    required = {'q_cur', 'v_cur', 'p_cur'};
    for k = 1:numel(required)
        if ~isfield(state_num, required{k})
            error('BE2_full_continuous_forced_error_norms:MissingStateField', ...
                'state_num missing %s.', required{k});
        end
    end
    if ~isequal(size(state_num.q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_full_continuous_forced_error_norms:BadQShape', ...
            'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state_num.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_full_continuous_forced_error_norms:BadVShape', ...
            'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(state_num.p_cur), [ops.Ny, ops.Nx])
        error('BE2_full_continuous_forced_error_norms:BadPressureShape', ...
            'p_cur must be Ny-by-Nx.');
    end
end

function value = rms_norm(x)
    value = sqrt(mean(x(:).^2));
end
