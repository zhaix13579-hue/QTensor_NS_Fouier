function diag = test_BE2_compare_vtilde_vprojected_errors()
%TEST_BE2_COMPARE_VTILDE_VPROJECTED_ERRORS Projection-effect diagnostics.
    report = BE2_temporal_convergence_smoke_experiment_v2();
    ops = BE2_periodic_operators(report.Nx, report.Ny, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', report.dt_list(1)));
    opts = BE2_default_options(struct('radau_nq', 3));
    opts.dt_list = report.dt_list;
    ncmp = numel(report.dt_list);
    cmp = BE2_compare_vtilde_vprojected_errors(report.final_states(1:ncmp), ...
        report.final_states{end}, ops, params, opts);

    required = {'vtilde_l2', 'vprojected_l2', 'projection_correction_l2', ...
        'projection_correction_order', 'vtilde_order', 'vprojected_order', ...
        'div_vtilde_l2', 'div_vprojected_l2'};
    for k = 1:numel(required)
        if ~isfield(cmp, required{k})
            error('test_BE2_compare_vtilde_vprojected_errors:MissingField', ...
                'missing %s.', required{k});
        end
    end
    vals = [cmp.vtilde_l2, cmp.vprojected_l2, cmp.projection_correction_l2, ...
        cmp.projection_correction_norm, cmp.div_vtilde_l2, cmp.div_vprojected_l2];
    if any(~isfinite(vals)) || any(vals < 0)
        error('test_BE2_compare_vtilde_vprojected_errors:BadValues', ...
            'comparison diagnostics must be finite and nonnegative.');
    end
    if ~cmp.projection_reduces_divergence || ...
            max(cmp.div_vprojected_l2) > max(cmp.div_vtilde_l2)
        error('test_BE2_compare_vtilde_vprojected_errors:ProjectionDivergence', ...
            'projection should reduce divergence in the comparison runs.');
    end

    diag = struct();
    diag.vtilde_l2 = cmp.vtilde_l2;
    diag.vprojected_l2 = cmp.vprojected_l2;
    diag.projection_correction_l2 = cmp.projection_correction_l2;
    diag.vtilde_order = cmp.vtilde_order;
    diag.vprojected_order = cmp.vprojected_order;
    diag.projection_correction_order = cmp.projection_correction_order;
    diag.max_div_vtilde_l2 = max(cmp.div_vtilde_l2);
    diag.max_div_vprojected_l2 = max(cmp.div_vprojected_l2);
end
