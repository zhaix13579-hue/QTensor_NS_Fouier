function diag = test_BE2_operator_scaling_diagnostics()
%TEST_BE2_OPERATOR_SCALING_DIAGNOSTICS Analytic JVP response scale checks.
    s = load(fullfile(fileparts(mfilename('fullpath')), 'fixtures', ...
        'BE2_coupled_directional_audit_case_v1.mat'), 'audit');
    audit = s.audit;
    ops = BE2_periodic_operators(audit.Nx, audit.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(audit.opts_relevant);
    op = BE2_make_jvp_operator_periodic( ...
        audit.U_base, audit.q_cur, audit.q_prev, audit.v_cur, audit.v_prev, ...
        audit.p_cur, ops, audit.params, opts);
    original_U = op.U_base_vec;
    original_R = op.R_base;
    original_qbar = op.ctx.qbar_raw;

    scale = BE2_operator_scaling_diagnostics(op, opts);

    numeric_values = [scale.n; scale.R_base_norm; scale.sample_count; ...
        scale.input_norms(:); scale.output_norms(:); ...
        scale.output_over_input_ratios(:); scale.estimated_operator_norm; ...
        scale.estimated_min_response; scale.estimated_condition_indicator; ...
        scale.q_component_response_norm; scale.v_component_response_norm; ...
        scale.q_to_q_response_norm; scale.q_to_v_response_norm; ...
        scale.v_to_q_response_norm; scale.v_to_v_response_norm];
    if any(~isfinite(numeric_values)) || scale.has_naninf
        error('test_BE2_operator_scaling_diagnostics:NonFinite', ...
            'operator scaling diagnostics contain NaN/Inf.');
    end
    if scale.estimated_operator_norm <= 0 || scale.estimated_min_response <= 0
        error('test_BE2_operator_scaling_diagnostics:ZeroResponse', ...
            'estimated operator response should be positive.');
    end
    if scale.q_to_q_response_norm <= 0 || scale.q_to_v_response_norm <= 0 || ...
            scale.v_to_q_response_norm <= 0 || scale.v_to_v_response_norm <= 0
        error('test_BE2_operator_scaling_diagnostics:MissingBlockResponse', ...
            'q-only and v-only directions should both produce block responses.');
    end
    mutation_error = max([norm(op.U_base_vec(:) - original_U(:), inf), ...
        norm(op.R_base(:) - original_R(:), inf), ...
        norm(op.ctx.qbar_raw(:) - original_qbar(:), inf)]);
    assert_below(mutation_error, 0, 'operator mutation');

    diag = struct();
    diag.n = scale.n;
    diag.sample_count = scale.sample_count;
    diag.R_base_norm = scale.R_base_norm;
    diag.estimated_operator_norm = scale.estimated_operator_norm;
    diag.estimated_min_response = scale.estimated_min_response;
    diag.estimated_condition_indicator = scale.estimated_condition_indicator;
    diag.q_to_q_response_norm = scale.q_to_q_response_norm;
    diag.q_to_v_response_norm = scale.q_to_v_response_norm;
    diag.v_to_q_response_norm = scale.v_to_q_response_norm;
    diag.v_to_v_response_norm = scale.v_to_v_response_norm;
    diag.operator_mutation_inf = mutation_error;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_operator_scaling_diagnostics:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
