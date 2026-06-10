function diag = test_BE2_pressure_correction_manufactured_step()
%TEST_BE2_PRESSURE_CORRECTION_MANUFACTURED_STEP Exact-data projection step.
    ops = BE2_periodic_operators(16, 16, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-2, 'rho_s', 1.1));
    opts = BE2_default_options();
    out = BE2_pressure_correction_manufactured_step(0.2, params.dt, ops, params, opts);

    vals = [out.v_tilde(:); out.v_new(:); out.p_new(:)];
    if any(~isfinite(vals))
        error('test_BE2_pressure_correction_manufactured_step:NonFinite', ...
            'manufactured projection step output must be finite.');
    end
    if out.error.v_l2 > 1.0e-12 || out.error.p_zero_mean_l2 > 1.0e-11 || ...
            out.error.gradp_l2 > 1.0e-10
        error('test_BE2_pressure_correction_manufactured_step:LargeError', ...
            'projection did not recover manufactured exact fields to tolerance.');
    end
    if out.div_vprojected_l2 > 1.0e-10 || ...
            out.div_vprojected_l2 > out.div_vtilde_l2 + 1.0e-14
        error('test_BE2_pressure_correction_manufactured_step:BadDivergence', ...
            'projection should reduce divergence to near roundoff.');
    end
    if abs(out.pressure_mean) > 1.0e-10 || out.proj_info.v3_change_norm ~= 0
        error('test_BE2_pressure_correction_manufactured_step:BadInvariant', ...
            'projection should keep pressure zero-mean and leave v3 unchanged.');
    end

    diag = struct();
    diag.v_l2 = out.error.v_l2;
    diag.p_zero_mean_l2 = out.error.p_zero_mean_l2;
    diag.gradp_l2 = out.error.gradp_l2;
    diag.div_vtilde_l2 = out.div_vtilde_l2;
    diag.div_vprojected_l2 = out.div_vprojected_l2;
    diag.pressure_mean = out.pressure_mean;
    diag.v3_change_norm = out.proj_info.v3_change_norm;
end
