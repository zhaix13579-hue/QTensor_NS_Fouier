function diag = test_BE2_velocity_residual_term_scaling()
%TEST_BE2_VELOCITY_RESIDUAL_TERM_SCALING Momentum term scaling diagnostics.
    opts = struct('collect_velocity_term_history', true, ...
        'convergence_T', 2.0e-5, 'convergence_max_steps', 40);
    report = BE2_temporal_convergence_smoke_experiment_v2(opts);
    scal = BE2_velocity_residual_term_scaling(report, [], [], opts);
    fields = {'rho_v_term_norm', 'adv_v_term_norm', 'divN_Iplus_norm', ...
        'viscous_term_norm', 'divKM4_term_norm', 'gradQ_Iplus_norm', ...
        'pressure_grad_norm', 'projection_correction_norm', ...
        'velocity_residual_norm'};
    for k = 1:numel(fields)
        values = scal.(fields{k});
        if numel(values) ~= numel(scal.dt_list) || ...
                any(~isfinite(values)) || any(values < 0)
            error('test_BE2_velocity_residual_term_scaling:BadTermValues', ...
                '%s must be finite and nonnegative for each dt.', fields{k});
        end
    end
    if scal.has_naninf || isempty(scal.dominant_term)
        error('test_BE2_velocity_residual_term_scaling:BadSummary', ...
            'term scaling summary should be finite and have a dominant term.');
    end

    diag = struct();
    diag.dt_list = scal.dt_list;
    diag.rho_v_term_norm = scal.rho_v_term_norm;
    diag.adv_v_term_norm = scal.adv_v_term_norm;
    diag.pressure_grad_norm = scal.pressure_grad_norm;
    diag.projection_correction_norm = scal.projection_correction_norm;
    diag.velocity_residual_norm = scal.velocity_residual_norm;
    diag.pressure_to_rho_ratio = scal.pressure_to_rho_ratio;
    diag.projection_to_velocity_ratio = scal.projection_to_velocity_ratio;
    diag.dominant_term = scal.dominant_term;
    diag.term_scaling_conclusion = scal.term_scaling_conclusion;
end
