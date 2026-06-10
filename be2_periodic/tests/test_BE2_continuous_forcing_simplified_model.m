function diag = test_BE2_continuous_forcing_simplified_model()
%TEST_BE2_CONTINUOUS_FORCING_SIMPLIFIED_MODEL Continuous forcing sanity.
    [ops, params, opts] = setup_case();
    forcing = BE2_continuous_forcing_simplified_model(0.21, ops, params, opts);
    if ~strcmp(forcing.model, 'velocity_pressure_only') || ...
            ~forcing.experiment_only || ~forcing.continuous_time_forcing
        error('test_BE2_continuous_forcing_simplified_model:BadMetadata', ...
            'forcing metadata is incorrect.');
    end
    if any(~isfinite(forcing.f_Q(:))) || any(~isfinite(forcing.f_v(:)))
        error('test_BE2_continuous_forcing_simplified_model:NonFinite', ...
            'continuous forcing contains NaN/Inf.');
    end
    if forcing.div_v_l2 > 1.0e-12 || abs(forcing.pressure_mean) > 1.0e-12 || ...
            ~forcing.q_margin.is_admissible
        error('test_BE2_continuous_forcing_simplified_model:BadExactDiagnostics', ...
            'exact field diagnostics are not valid.');
    end

    diag = struct();
    diag.f_Q_norm = forcing.term_norms.f_Q;
    diag.f_v_norm = forcing.term_norms.f_v;
    diag.rho_v_t_norm = forcing.term_norms.rho_v_t;
    diag.gradp_norm = forcing.term_norms.gradp;
    diag.viscous_norm = forcing.term_norms.viscous;
    diag.div_v_l2 = forcing.div_v_l2;
    diag.pressure_mean = forcing.pressure_mean;
end

function [ops, params, opts] = setup_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.1, 'eta', 0.6));
    opts = BE2_default_options(struct('continuous_forced_model', 'velocity_pressure_only'));
end

