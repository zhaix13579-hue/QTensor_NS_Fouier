function diag = test_BE2_velocity_error_diagnostics()
%TEST_BE2_VELOCITY_ERROR_DIAGNOSTICS Component velocity diagnostics.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5));
    opts = BE2_default_options(struct('radau_nq', 3));
    ref = BE2_make_convergence_initial_state(ops, params, opts);
    num = ref;
    num.v_cur(:, :, 1) = num.v_cur(:, :, 1) + 0.01 * sin(ops.X);
    num.v_cur(:, :, 2) = num.v_cur(:, :, 2) + 0.02 * cos(ops.Y);
    num.v_cur(:, :, 3) = num.v_cur(:, :, 3) + 0.03 * sin(ops.X - ops.Y);

    vdiag = BE2_velocity_error_diagnostics(num, ref, ops, params, opts);
    required = {'v_l2', 'v_linf', 'v1_l2', 'v2_l2', 'v3_l2', ...
        'div_v_l2', 'div_v_linf', 'curl_or_vorticity_l2', 'grad_v_l2', ...
        'v_mean_error', 'v_component_dominance'};
    for k = 1:numel(required)
        if ~isfield(vdiag, required{k})
            error('test_BE2_velocity_error_diagnostics:MissingField', ...
                'missing %s.', required{k});
        end
    end
    vals = [vdiag.v_l2, vdiag.v_linf, vdiag.v1_l2, vdiag.v2_l2, ...
        vdiag.v3_l2, vdiag.div_v_l2, vdiag.div_v_linf, ...
        vdiag.curl_or_vorticity_l2, vdiag.grad_v_l2, vdiag.v_mean_error_l2];
    if any(~isfinite(vals)) || any(vals < 0)
        error('test_BE2_velocity_error_diagnostics:BadValues', ...
            'velocity diagnostics must be finite and nonnegative.');
    end
    if ~strcmp(vdiag.v_component_dominance, 'v3')
        error('test_BE2_velocity_error_diagnostics:BadDominance', ...
            'v3 should dominate this constructed velocity error.');
    end

    diag = struct();
    diag.v_l2 = vdiag.v_l2;
    diag.v1_l2 = vdiag.v1_l2;
    diag.v2_l2 = vdiag.v2_l2;
    diag.v3_l2 = vdiag.v3_l2;
    diag.div_v_l2 = vdiag.div_v_l2;
    diag.grad_v_l2 = vdiag.grad_v_l2;
    diag.v_component_dominance = vdiag.v_component_dominance;
end
