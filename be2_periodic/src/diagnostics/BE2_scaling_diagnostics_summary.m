function summary = BE2_scaling_diagnostics_summary(cmp)
%BE2_SCALING_DIAGNOSTICS_SUMMARY Extract compact q/v scaling GMRES results.
    validate_cmp(cmp);
    summary = struct();
    summary.unscaled_flag = cmp.unscaled.flag;
    summary.unscaled_relres = cmp.unscaled.relres;
    summary.unscaled_explicit_linear_residual_ratio = ...
        cmp.unscaled.explicit_linear_residual_ratio;
    summary.scaled_flag = cmp.scaled.flag;
    summary.scaled_relres = cmp.scaled.relres;
    summary.scaled_explicit_linear_residual_ratio = ...
        cmp.scaled.explicit_linear_residual_ratio;
    summary.scaled_system_residual_ratio = cmp.scaled.scaled_system_residual_ratio;
    summary.scaled_over_unscaled_ratio = ...
        cmp.scaled.explicit_linear_residual_ratio / ...
        max(cmp.unscaled.explicit_linear_residual_ratio, eps);
    summary.q_scale = cmp.scaling.q_scale;
    summary.v_scale = cmp.scaling.v_scale;
    summary.res_q_scale = cmp.scaling.res_q_scale;
    summary.res_v_scale = cmp.scaling.res_v_scale;
    summary.scaling_valid = cmp.scaling.valid;
    summary.q_margin_min_distance_to_lower = cmp.q_margin.min_distance_to_lower;
    summary.q_margin_min_distance_to_upper = cmp.q_margin.min_distance_to_upper;
    summary.q_margin_close_to_boundary = cmp.q_margin.is_close_to_boundary;
    summary.recommendation = cmp.recommendation;
    summary.has_naninf = cmp.has_naninf;
end

function validate_cmp(cmp)
    required = {'unscaled', 'scaled', 'scaling', 'q_margin', 'recommendation', 'has_naninf'};
    for k = 1:numel(required)
        if ~isfield(cmp, required{k})
            error('BE2_scaling_diagnostics_summary:MissingField', ...
                'comparison missing field %s.', required{k});
        end
    end
end
