function cmp = BE2_compare_picard_newton_step_diagnostics( ...
    q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, opts)
%BE2_COMPARE_PICARD_NEWTON_STEP_DIAGNOSTICS Compare smoke steppers on one input.
    if nargin < 7 || isempty(params)
        params = struct();
    end
    if nargin < 8 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);

    [picard_state, picard_info] = BE2_step2_picard_smoke( ...
        q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, opts);
    [newton_state, newton_info] = BE2_step2_newton_smoke( ...
        q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, opts);

    picard_summary = BE2_step_summary_fixture(picard_state, picard_info, ops, params, opts);
    newton_summary = BE2_step_summary_fixture(newton_state, newton_info, ops, params, opts);

    cmp = struct();
    cmp.picard = compact_summary(picard_summary);
    cmp.picard.iterations = picard_summary.iterations;
    cmp.picard.alpha_history = picard_summary.accepted_alpha_history;

    cmp.newton = compact_summary(newton_summary);
    cmp.newton.iterations = newton_summary.iterations;
    cmp.newton.accepted_alpha_history = newton_summary.accepted_alpha_history;
    cmp.newton.gmres_relres = newton_summary.gmres_relres;
    cmp.newton.used_analytic_jvp = newton_summary.used_analytic_jvp;

    cmp.newton_better_residual = ...
        newton_summary.residual_reduction_ratio < picard_summary.residual_reduction_ratio;
    cmp.both_projected_div_small = ...
        picard_summary.div_reduction_ratio < 1.0e-6 && ...
        newton_summary.div_reduction_ratio < 1.0e-6;
    cmp.both_q_admissible = picard_summary.q_admissible && newton_summary.q_admissible;
    cmp.both_pressure_mean_small = ...
        abs(picard_summary.pressure_mean) < 1.0e-10 && ...
        abs(newton_summary.pressure_mean) < 1.0e-10;
end

function out = compact_summary(summary)
    out = struct();
    out.initial_residual_norm = summary.initial_residual_norm;
    out.final_residual_norm = summary.final_residual_norm;
    out.residual_reduction_ratio = summary.residual_reduction_ratio;
    out.q_admissible = summary.q_admissible;
    out.div_after_projection = summary.div_after_projection;
    out.div_reduction_ratio = summary.div_reduction_ratio;
    out.pressure_mean = summary.pressure_mean;
    out.q_min_lambda = summary.q_min_lambda;
    out.q_max_lambda = summary.q_max_lambda;
    out.q_distance_to_lower = summary.q_distance_to_lower;
    out.q_distance_to_upper = summary.q_distance_to_upper;
    out.q_close_to_boundary = summary.q_close_to_boundary;
    out.step_accepted = summary.step_accepted;
    out.reason = summary.reason;
end
