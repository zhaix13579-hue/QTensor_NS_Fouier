function err = BE2_compute_state_error_norms_v2(state_coarse, state_ref, ops, params, opts)
%BE2_COMPUTE_STATE_ERROR_NORMS_V2 q/v-primary same-grid error diagnostics.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_state_pair(state_coarse, state_ref, ops);

    dq = state_coarse.q_cur - state_ref.q_cur;
    dv = state_coarse.v_cur - state_ref.v_cur;
    perr = BE2_pressure_error_diagnostics(state_coarse.p_cur, state_ref.p_cur, ...
        ops, params, opts);

    err = struct();
    err.q_l2 = rms_norm(dq);
    err.v_l2 = rms_norm(dv);
    err.p_zero_mean_l2 = perr.zero_mean_l2;
    err.gradp_l2 = perr.gradient_l2;
    err.q_linf = max(abs(dq(:)));
    err.v_linf = max(abs(dv(:)));
    err.p_zero_mean_linf = perr.zero_mean_linf;
    err.gradp_linf = perr.gradient_linf;
    err.combined_qv_l2 = sqrt(err.q_l2^2 + err.v_l2^2);
    err.combined_qv_linf = max(err.q_linf, err.v_linf);
    err.combined_with_pressure_l2 = sqrt(err.q_l2^2 + err.v_l2^2 + ...
        err.p_zero_mean_l2^2);
    err.pressure_diagnostics = perr;
end

function n = rms_norm(x)
    n = sqrt(mean(x(:).^2));
end

function validate_state_pair(a, b, ops)
    required = {'q_cur', 'v_cur', 'p_cur'};
    for k = 1:numel(required)
        if ~isfield(a, required{k}) || ~isfield(b, required{k})
            error('BE2_compute_state_error_norms_v2:MissingField', ...
                'states must contain %s.', required{k});
        end
    end
    if ~isequal(size(a.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(b.q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_compute_state_error_norms_v2:BadQShape', 'q_cur shape mismatch.');
    end
    if ~isequal(size(a.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(b.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_compute_state_error_norms_v2:BadVShape', 'v_cur shape mismatch.');
    end
    if ~isequal(size(a.p_cur), [ops.Ny, ops.Nx]) || ...
            ~isequal(size(b.p_cur), [ops.Ny, ops.Nx])
        error('BE2_compute_state_error_norms_v2:BadPShape', 'p_cur shape mismatch.');
    end
end
