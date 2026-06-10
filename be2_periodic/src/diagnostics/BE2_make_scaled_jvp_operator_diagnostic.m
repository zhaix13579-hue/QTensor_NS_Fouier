function scaled_op = BE2_make_scaled_jvp_operator_diagnostic(op, scales, opts)
%BE2_MAKE_SCALED_JVP_OPERATOR_DIAGNOSTIC Build q/v-scaled JVP diagnostic op.
%   The scaled coordinate is y, with deltaU = Sx*y and scaled output
%   Sr*J*deltaU.  This wrapper is diagnostic-only.
    if nargin < 3 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_inputs(op, scales);

    scaled_op = struct();
    scaled_op.apply = @(y) apply_scaled(op, scales, y);
    scaled_op.to_scaled_rhs = @(rhs) apply_residual_scale(rhs, scales, op.ops);
    scaled_op.from_scaled_solution = @(y) apply_unknown_scale(y, scales, op.ops);
    scaled_op.scales = scales;
    scaled_op.size = op.size;
    scaled_op.base_op = op;
end

function Jy = apply_scaled(op, scales, y)
    deltaU = apply_unknown_scale(y, scales, op.ops);
    JdeltaU = BE2_apply_jvp_operator_periodic(op, deltaU);
    Jy = apply_residual_scale(JdeltaU, scales, op.ops);
end

function out = apply_unknown_scale(vec, scales, ops)
    [q, v] = BE2_unpack_unknown_qv(vec, ops);
    out = BE2_pack_unknown_qv(scales.q_scale .* q, scales.v_scale .* v);
end

function out = apply_residual_scale(vec, scales, ops)
    [q, v] = BE2_unpack_unknown_qv(vec, ops);
    out = BE2_pack_unknown_qv(scales.res_q_scale .* q, scales.res_v_scale .* v);
end

function validate_inputs(op, scales)
    if ~isstruct(op) || ~isfield(op, 'apply') || ~isa(op.apply, 'function_handle')
        error('BE2_make_scaled_jvp_operator_diagnostic:InvalidOperator', ...
            'op must contain an apply function handle.');
    end
    if ~isfield(op, 'size') || ~isfield(op, 'ops')
        error('BE2_make_scaled_jvp_operator_diagnostic:InvalidOperatorFields', ...
            'op must contain size and ops fields.');
    end
    required = {'q_scale', 'v_scale', 'res_q_scale', 'res_v_scale', 'valid'};
    for k = 1:numel(required)
        if ~isfield(scales, required{k})
            error('BE2_make_scaled_jvp_operator_diagnostic:MissingScaleField', ...
                'scales missing field %s.', required{k});
        end
    end
    vals = [scales.q_scale, scales.v_scale, scales.res_q_scale, scales.res_v_scale];
    if ~scales.valid || any(~isfinite(vals)) || any(vals <= 0)
        error('BE2_make_scaled_jvp_operator_diagnostic:InvalidScales', ...
            'scales must be valid, finite, and positive.');
    end
end
