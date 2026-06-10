function diag = BE2_operator_scaling_diagnostics(op, opts)
%BE2_OPERATOR_SCALING_DIAGNOSTICS Estimate analytic JVP response scales.
%   This diagnostic samples deterministic q-only, v-only, and mixed
%   directions through op.apply.  It does not build a preconditioner.
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_operator(op);

    ops = op.ops;
    q_dir = make_q_direction(ops);
    v_dir = make_v_direction(ops);
    zero_q = zeros(ops.Ny, ops.Nx, 5);
    zero_v = zeros(ops.Ny, ops.Nx, 3);

    dU_q = normalize_vec(BE2_pack_unknown_qv(q_dir, zero_v));
    dU_v = normalize_vec(BE2_pack_unknown_qv(zero_q, v_dir));
    dU_mixed = normalize_vec(0.7 .* dU_q - 0.4 .* dU_v);
    directions = {dU_q, dU_v, dU_mixed};

    input_norms = zeros(numel(directions), 1);
    output_norms = zeros(numel(directions), 1);
    ratios = zeros(numel(directions), 1);
    has_naninf = false;

    for k = 1:numel(directions)
        dU = directions{k};
        JdU = BE2_apply_jvp_operator_periodic(op, dU);
        input_norms(k) = norm(dU(:), 2);
        output_norms(k) = norm(JdU(:), 2);
        ratios(k) = output_norms(k) / max(input_norms(k), eps);
        has_naninf = has_naninf || any(~isfinite(JdU(:))) || ~isfinite(ratios(k));
    end

    Jq = BE2_apply_jvp_operator_periodic(op, dU_q);
    Jv = BE2_apply_jvp_operator_periodic(op, dU_v);
    Jm = BE2_apply_jvp_operator_periodic(op, dU_mixed);
    [Jq_q, Jq_v] = BE2_unpack_unknown_qv(Jq, ops);
    [Jv_q, Jv_v] = BE2_unpack_unknown_qv(Jv, ops);
    [Jm_q, Jm_v] = BE2_unpack_unknown_qv(Jm, ops);

    positive_ratios = ratios(ratios > 0 & isfinite(ratios));
    if isempty(positive_ratios)
        min_response = NaN;
    else
        min_response = min(positive_ratios);
    end

    diag = struct();
    diag.n = op.size(1);
    diag.R_base_norm = op.R_base_norm;
    diag.sample_count = numel(directions);
    diag.input_norms = input_norms;
    diag.output_norms = output_norms;
    diag.output_over_input_ratios = ratios;
    diag.estimated_operator_norm = max(ratios);
    diag.estimated_min_response = min_response;
    diag.estimated_condition_indicator = max(ratios) / max(min_response, eps);
    diag.q_component_response_norm = norm(Jm_q(:), 2);
    diag.v_component_response_norm = norm(Jm_v(:), 2);
    diag.q_to_q_response_norm = norm(Jq_q(:), 2) / max(norm(dU_q(:), 2), eps);
    diag.q_to_v_response_norm = norm(Jq_v(:), 2) / max(norm(dU_q(:), 2), eps);
    diag.v_to_q_response_norm = norm(Jv_q(:), 2) / max(norm(dU_v(:), 2), eps);
    diag.v_to_v_response_norm = norm(Jv_v(:), 2) / max(norm(dU_v(:), 2), eps);
    diag.has_naninf = has_naninf;
end

function d = normalize_vec(d)
    nrm = norm(d(:), 2);
    if nrm == 0
        error('BE2_operator_scaling_diagnostics:ZeroDirection', ...
            'deterministic diagnostic direction has zero norm.');
    end
    d = d(:) ./ nrm;
end

function q = make_q_direction(ops)
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.11 * sin(ops.X + 0.2);
    q(:, :, 2) = 0.07 * cos(ops.Y - 0.4);
    q(:, :, 3) = 0.05 * sin(ops.X + ops.Y);
    q(:, :, 4) = 0.04 * cos(ops.X - ops.Y + 0.1);
    q(:, :, 5) = 0.03 * sin(2 * ops.X - ops.Y);
end

function v = make_v_direction(ops)
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = 0.12 * cos(ops.X - 0.3);
    v(:, :, 2) = 0.09 * sin(ops.Y + 0.5);
    v(:, :, 3) = 0.06 * cos(ops.X - ops.Y);
end

function validate_operator(op)
    if ~isstruct(op) || ~isfield(op, 'apply') || ~isa(op.apply, 'function_handle')
        error('BE2_operator_scaling_diagnostics:InvalidOperator', ...
            'op must contain an apply function handle.');
    end
    required = {'size', 'R_base_norm', 'ops'};
    for k = 1:numel(required)
        if ~isfield(op, required{k})
            error('BE2_operator_scaling_diagnostics:MissingOperatorField', ...
                'op missing field %s.', required{k});
        end
    end
end
