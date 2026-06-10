function diag = test_BE2_estimate_qv_block_scales()
%TEST_BE2_ESTIMATE_QV_BLOCK_SCALES Tests q/v scale estimation diagnostics.
    op = make_audit_operator();
    original_U = op.U_base_vec;
    original_R = op.R_base;
    original_qbar = op.ctx.qbar_raw;

    scales = BE2_estimate_qv_block_scales(op, op.opts);
    values = [scales.q_scale; scales.v_scale; scales.res_q_scale; ...
        scales.res_v_scale; scales.input_q_norm; scales.input_v_norm; ...
        scales.response_q_norm; scales.response_v_norm; ...
        scales.q_to_q_response_norm; scales.q_to_v_response_norm; ...
        scales.v_to_q_response_norm; scales.v_to_v_response_norm];

    if ~scales.valid || any(~isfinite(values)) || any(values <= 0)
        error('test_BE2_estimate_qv_block_scales:InvalidScales', ...
            'q/v block scale diagnostics are invalid.');
    end
    mutation_error = max([norm(op.U_base_vec(:) - original_U(:), inf), ...
        norm(op.R_base(:) - original_R(:), inf), ...
        norm(op.ctx.qbar_raw(:) - original_qbar(:), inf)]);
    assert_below(mutation_error, 0, 'operator mutation');

    diag = struct();
    diag.q_scale = scales.q_scale;
    diag.v_scale = scales.v_scale;
    diag.res_q_scale = scales.res_q_scale;
    diag.res_v_scale = scales.res_v_scale;
    diag.q_to_q_response_norm = scales.q_to_q_response_norm;
    diag.q_to_v_response_norm = scales.q_to_v_response_norm;
    diag.v_to_q_response_norm = scales.v_to_q_response_norm;
    diag.v_to_v_response_norm = scales.v_to_v_response_norm;
    diag.valid = scales.valid;
    diag.operator_mutation_inf = mutation_error;
end

function op = make_audit_operator()
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);
    op = BE2_make_jvp_operator_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_estimate_qv_block_scales:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
