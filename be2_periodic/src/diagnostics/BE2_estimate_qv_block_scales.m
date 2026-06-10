function scales = BE2_estimate_qv_block_scales(op, opts)
%BE2_ESTIMATE_QV_BLOCK_SCALES Estimate q/v block scales for JVP diagnostics.
%   The estimate samples deterministic q-only and v-only directions through
%   the analytic matrix-free operator.  It does not modify the operator.
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_operator(op);

    ops = op.ops;
    zero_q = zeros(ops.Ny, ops.Nx, 5);
    zero_v = zeros(ops.Ny, ops.Nx, 3);
    dq = make_q_direction(ops);
    dv = make_v_direction(ops);

    dU_q = normalize_vec(BE2_pack_unknown_qv(dq, zero_v));
    dU_v = normalize_vec(BE2_pack_unknown_qv(zero_q, dv));
    Jq = BE2_apply_jvp_operator_periodic(op, dU_q);
    Jv = BE2_apply_jvp_operator_periodic(op, dU_v);

    [Jq_q, Jq_v] = BE2_unpack_unknown_qv(Jq, ops);
    [Jv_q, Jv_v] = BE2_unpack_unknown_qv(Jv, ops);

    q_to_q = norm(Jq_q(:), 2) / max(norm(dU_q(:), 2), eps);
    q_to_v = norm(Jq_v(:), 2) / max(norm(dU_q(:), 2), eps);
    v_to_q = norm(Jv_q(:), 2) / max(norm(dU_v(:), 2), eps);
    v_to_v = norm(Jv_v(:), 2) / max(norm(dU_v(:), 2), eps);

    q_col = max([q_to_q, q_to_v, eps]);
    v_col = max([v_to_q, v_to_v, eps]);
    q_row = max([q_to_q, v_to_q, eps]);
    v_row = max([q_to_v, v_to_v, eps]);

    scales = struct();
    scales.q_scale = sqrt(v_col / q_col);
    scales.v_scale = sqrt(q_col / v_col);
    scales.res_q_scale = sqrt(v_row / q_row);
    scales.res_v_scale = sqrt(q_row / v_row);
    scales.input_q_norm = norm(dU_q(:), 2);
    scales.input_v_norm = norm(dU_v(:), 2);
    scales.response_q_norm = max(norm(Jq_q(:), 2), norm(Jv_q(:), 2));
    scales.response_v_norm = max(norm(Jq_v(:), 2), norm(Jv_v(:), 2));
    scales.q_to_q_response_norm = q_to_q;
    scales.q_to_v_response_norm = q_to_v;
    scales.v_to_q_response_norm = v_to_q;
    scales.v_to_v_response_norm = v_to_v;
    scales.valid = all(isfinite([scales.q_scale, scales.v_scale, ...
        scales.res_q_scale, scales.res_v_scale])) && ...
        all([scales.q_scale, scales.v_scale, scales.res_q_scale, scales.res_v_scale] > 0);
    if scales.valid
        scales.reason = 'valid';
    else
        scales.reason = 'nonpositive_or_nonfinite_scale';
    end
end

function d = normalize_vec(d)
    nrm = norm(d(:), 2);
    if nrm == 0
        error('BE2_estimate_qv_block_scales:ZeroDirection', ...
            'deterministic diagnostic direction has zero norm.');
    end
    d = d(:) ./ nrm;
end

function q = make_q_direction(ops)
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.09 * sin(ops.X + 0.17);
    q(:, :, 2) = 0.08 * cos(ops.Y - 0.31);
    q(:, :, 3) = 0.05 * sin(ops.X + ops.Y + 0.11);
    q(:, :, 4) = 0.04 * cos(ops.X - ops.Y - 0.23);
    q(:, :, 5) = 0.03 * sin(2 * ops.X - ops.Y + 0.19);
end

function v = make_v_direction(ops)
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = 0.11 * cos(ops.X + 0.13);
    v(:, :, 2) = 0.10 * sin(ops.Y - 0.29);
    v(:, :, 3) = 0.07 * cos(ops.X - ops.Y + 0.37);
end

function validate_operator(op)
    if ~isstruct(op) || ~isfield(op, 'apply') || ~isa(op.apply, 'function_handle')
        error('BE2_estimate_qv_block_scales:InvalidOperator', ...
            'op must contain an apply function handle.');
    end
    required = {'size', 'ops'};
    for k = 1:numel(required)
        if ~isfield(op, required{k})
            error('BE2_estimate_qv_block_scales:MissingOperatorField', ...
                'op missing field %s.', required{k});
        end
    end
end
