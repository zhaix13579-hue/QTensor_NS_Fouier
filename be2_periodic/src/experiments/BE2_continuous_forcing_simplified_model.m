function forcing = BE2_continuous_forcing_simplified_model(t, ops, params, opts)
%BE2_CONTINUOUS_FORCING_SIMPLIFIED_MODEL Continuous experiment forcing.
%   Default model is velocity_pressure_only.  This helper is experiment-only.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    model = char(get_option(opts, 'continuous_forced_model', 'velocity_pressure_only'));
    if ~strcmp(model, 'velocity_pressure_only') && ~strcmp(model, 'qv_simplified_coupled')
        error('BE2_continuous_forcing_simplified_model:UnsupportedModel', ...
            'unsupported continuous_forced_model.');
    end

    exact = BE2_manufactured_qv_solution(t, ops, params, opts);
    deriv = BE2_manufactured_qv_time_derivatives(t, ops, params, opts);
    adv_v = BE2_advect_vfield_periodic(exact.v, exact.v, ops);
    gradp = BE2_pressure_gradient_periodic(exact.p, ops);
    div_sym = BE2_div_sym_kappa_periodic(exact.v, ops);

    f_v = params.rho_s .* deriv.v_t ...
        + params.rho_s .* adv_v ...
        + gradp ...
        - params.eta .* div_sym;
    f_Q = deriv.q_t;

    forcing = struct();
    forcing.experiment_only = true;
    forcing.continuous_time_forcing = true;
    forcing.model = model;
    forcing.t = t;
    forcing.f_Q = f_Q;
    forcing.f_v = f_v;
    forcing.exact = exact;
    forcing.derivatives = deriv;
    forcing.term_norms = struct();
    forcing.term_norms.rho_v_t = norm(reshape(params.rho_s .* deriv.v_t, [], 1), 2);
    forcing.term_norms.adv_v = norm(reshape(params.rho_s .* adv_v, [], 1), 2);
    forcing.term_norms.gradp = norm(gradp(:), 2);
    forcing.term_norms.viscous = norm(reshape(params.eta .* div_sym, [], 1), 2);
    forcing.term_norms.f_v = norm(f_v(:), 2);
    forcing.term_norms.f_Q = norm(f_Q(:), 2);
    forcing.q_margin = exact.q_margin;
    forcing.div_v_l2 = exact.div_v_l2;
    forcing.pressure_mean = exact.pressure_mean;
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
