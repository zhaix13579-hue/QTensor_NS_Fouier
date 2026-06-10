function err = BE2_compute_state_error_norms(state_coarse, state_ref, ops, params, opts)
%BE2_COMPUTE_STATE_ERROR_NORMS Direct same-grid q/v/p error norms.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_state_pair(state_coarse, state_ref, ops);

    dq = state_coarse.q_cur - state_ref.q_cur;
    dv = state_coarse.v_cur - state_ref.v_cur;
    pc = state_coarse.p_cur - mean(state_coarse.p_cur(:));
    pr = state_ref.p_cur - mean(state_ref.p_cur(:));
    dp = pc - pr;

    err = struct();
    err.q_l2 = rms_norm(dq);
    err.v_l2 = rms_norm(dv);
    err.p_l2 = rms_norm(dp);
    err.q_linf = max(abs(dq(:)));
    err.v_linf = max(abs(dv(:)));
    err.p_linf = max(abs(dp(:)));
    err.combined_l2 = sqrt(err.q_l2^2 + err.v_l2^2 + err.p_l2^2);
end

function n = rms_norm(x)
    n = sqrt(mean(x(:).^2));
end

function validate_state_pair(a, b, ops)
    required = {'q_cur', 'v_cur', 'p_cur'};
    for k = 1:numel(required)
        if ~isfield(a, required{k}) || ~isfield(b, required{k})
            error('BE2_compute_state_error_norms:MissingField', ...
                'states must contain %s.', required{k});
        end
    end
    if ~isequal(size(a.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(b.q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_compute_state_error_norms:BadQShape', 'q_cur shape mismatch.');
    end
    if ~isequal(size(a.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(b.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_compute_state_error_norms:BadVShape', 'v_cur shape mismatch.');
    end
    if ~isequal(size(a.p_cur), [ops.Ny, ops.Nx]) || ...
            ~isequal(size(b.p_cur), [ops.Ny, ops.Nx])
        error('BE2_compute_state_error_norms:BadPShape', 'p_cur shape mismatch.');
    end
end
