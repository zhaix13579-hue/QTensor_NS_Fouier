function report = BE2_velocity_convergence_with_fft_startup(opts)
%BE2_VELOCITY_CONVERGENCE_WITH_FFT_STARTUP Velocity diagnostics using FFT startup.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts.startup_policy = 'fft_first_order_startup';
    vreport = BE2_temporal_convergence_velocity_diagnostics(opts);
    base = vreport.base_report;

    report = struct();
    report.experiment_name = 'velocity_convergence_with_fft_startup';
    report.dt_list = vreport.dt_list;
    report.dt_ref = vreport.dt_ref;
    report.T = vreport.T;
    report.startup_policy = 'fft_first_order_startup';
    report.v_orders = vreport.v_orders;
    report.vtilde_orders = vreport.vtilde_orders;
    report.vprojected_orders = vreport.vprojected_orders;
    report.q_orders = base.orders.q_l2;
    report.combined_qv_orders = base.orders.combined_qv_l2;
    report.errors = base.errors;
    report.projection_diagnostics = struct('max_div_after_projection', ...
        vreport.max_div_after_projection, 'div_vprojected_l2', ...
        vreport.div_vprojected_l2, 'div_vtilde_l2', vreport.div_vtilde_l2);
    report.q_margin = struct('min_distance_to_lower', vreport.q_margin_min);
    report.reference_quality = base.reference_quality;
    report.velocity_order_conclusion = vreport.velocity_order_conclusion;
    report.startup_parameter_warning = base.startup_parameter_warning;
    report.base_velocity_report = vreport;
end
