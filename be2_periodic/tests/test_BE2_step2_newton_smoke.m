function diag = test_BE2_step2_newton_smoke()
%TEST_BE2_STEP2_NEWTON_SMOKE One small Newton smoke step.
    [fields, ops, params, opts] = smooth_case();
    [state_new, step_info] = BE2_step2_newton_smoke( ...
        fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, ...
        fields.p_cur, ops, params, opts);
    summary = BE2_step_diagnostics_summary(step_info);

    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 'v_tilde_new'};
    for k = 1:numel(required)
        if ~isfield(state_new, required{k})
            error('test_BE2_step2_newton_smoke:MissingStateField', ...
                'state_new missing %s.', required{k});
        end
    end
    if summary.final_residual_norm >= summary.initial_residual_norm || ...
            summary.residual_reduction_ratio >= 1.0e-6
        error('test_BE2_step2_newton_smoke:WeakResidualDecrease', ...
            'nonlinear residual did not decrease strongly enough.');
    end
    if ~summary.q_admissible || ~summary.used_analytic_jvp || ~summary.step_accepted
        error('test_BE2_step2_newton_smoke:BadStepStatus', ...
            'step should be accepted, admissible, and analytic-JVP based.');
    end
    if summary.div_reduction_ratio >= 1.0e-6
        error('test_BE2_step2_newton_smoke:ProjectionWeak', ...
            'projection divergence ratio %.16e too large.', summary.div_reduction_ratio);
    end
    if abs(summary.pressure_mean) > 1.0e-10
        error('test_BE2_step2_newton_smoke:PressureMean', ...
            'pressure mean %.16e is too large.', summary.pressure_mean);
    end
    if any_nonfinite_state(state_new)
        error('test_BE2_step2_newton_smoke:NonFinite', 'state contains NaN/Inf.');
    end

    diag = summary;
end

function tf = any_nonfinite_state(s)
    tf = any(~isfinite(s.q_prev(:))) || any(~isfinite(s.q_cur(:))) || ...
        any(~isfinite(s.v_prev(:))) || any(~isfinite(s.v_cur(:))) || ...
        any(~isfinite(s.p_cur(:))) || any(~isfinite(s.v_tilde_new(:)));
end

function [fields, ops, params, opts] = smooth_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, ...
        'gmres_maxit', 30, 'newton_smoke_max_iter', 6));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
end
