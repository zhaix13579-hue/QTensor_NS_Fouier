function summary = BE2_step_diagnostics_summary(step_info)
%BE2_STEP_DIAGNOSTICS_SUMMARY Extract compact smoke-step diagnostics.
    validate_step_info(step_info);

    summary = struct();
    summary.initial_residual_norm = step_info.initial_residual_norm;
    summary.final_residual_norm = step_info.final_residual_norm;
    summary.residual_reduction_ratio = step_info.residual_reduction_ratio;
    summary.div_before_projection = step_info.div_before_projection;
    summary.div_after_projection = step_info.div_after_projection;
    summary.div_reduction_ratio = step_info.div_reduction_ratio;
    summary.pressure_mean = step_info.pressure_mean;
    summary.q_min_lambda = step_info.q_margin.min_lambda;
    summary.q_max_lambda = step_info.q_margin.max_lambda;
    summary.q_min_distance_to_lower = step_info.q_margin.min_distance_to_lower;
    summary.q_min_distance_to_upper = step_info.q_margin.min_distance_to_upper;
    summary.q_close_to_boundary = step_info.q_margin.is_close_to_boundary;
    summary.q_admissible = step_info.q_admissible;
    summary.used_analytic_jvp = step_info.used_analytic_jvp;
    summary.step_accepted = step_info.step_accepted;
    summary.reason = step_info.reason;
end

function validate_step_info(step_info)
    required = {'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'div_before_projection', ...
        'div_after_projection', 'div_reduction_ratio', 'pressure_mean', ...
        'q_margin', 'q_admissible', 'used_analytic_jvp', 'step_accepted', 'reason'};
    for k = 1:numel(required)
        if ~isfield(step_info, required{k})
            error('BE2_step_diagnostics_summary:MissingField', ...
                'step_info missing field %s.', required{k});
        end
    end
end
