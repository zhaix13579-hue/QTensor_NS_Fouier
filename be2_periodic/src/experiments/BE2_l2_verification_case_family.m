function cases = BE2_l2_verification_case_family(opts)
%BE2_L2_VERIFICATION_CASE_FAMILY Smooth periodic L2 verification cases.
%   Experiment-only manufactured case definitions for Round 34.  These
%   cases do not modify residuals, JVPs, or any production trajectory path.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    Nx = get_option(opts, 'l2_case_Nx', get_option(opts, 'Nx', 4));
    Ny = get_option(opts, 'l2_case_Ny', get_option(opts, 'Ny', Nx));
    Lx = get_option(opts, 'Lx', 2*pi);
    Ly = get_option(opts, 'Ly', 2*pi);
    t0 = get_option(opts, 'l2_case_t0', get_option(opts, 't0', 0.0));
    ops = BE2_periodic_operators(Nx, Ny, Lx, Ly);
    params = l2_default_params(get_option(opts, 'dt', 1.0e-3));
    base_opts = BE2_default_options(struct('radau_nq', 5, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'q_boundary_warning_margin', 1.0e-3));
    base_opts = override_options(base_opts, opts);

    cases = make_cases();
    for k = 1:numel(cases)
        case_opts = options_for_case(base_opts, cases(k));
        exact = BE2_manufactured_qv_solution(t0, ops, params, case_opts);
        closure = BE2_closure_from_qbar_periodic(exact.q, params, case_opts);
        forcing = BE2_continuous_forcing_full_be2_terms(t0, ops, params, case_opts);
        cases(k).opts = case_opts;
        cases(k).diagnostics = struct();
        cases(k).diagnostics.t = t0;
        cases(k).diagnostics.q_admissible = exact.q_margin.is_admissible;
        cases(k).diagnostics.q_margin = exact.q_margin;
        cases(k).diagnostics.qbar_projection_count = closure.proj_info.projection_count;
        cases(k).diagnostics.qbar_max_projection_correction = closure.proj_info.max_correction_inf;
        cases(k).diagnostics.div_v_l2 = exact.div_v_l2;
        cases(k).diagnostics.pressure_mean = exact.pressure_mean;
        cases(k).diagnostics.forcing_finite = all(isfinite([forcing.f_Q(:); forcing.f_v(:)]));
        cases(k).diagnostics.forcing_norm = sqrt(norm(forcing.f_Q(:), 2).^2 + ...
            norm(forcing.f_v(:), 2).^2);
        cases(k).diagnostics.forcing_projection_count = forcing.projection_count;
        cases(k).diagnostics.no_nan_inf = all(isfinite([exact.q(:); exact.v(:); ...
            exact.p(:); forcing.f_Q(:); forcing.f_v(:)]));
    end
end

function cases = make_cases()
    template = struct('name', '', 'q_amplitude', NaN, ...
        'v_amplitude', NaN, 'v3_amplitude', NaN, ...
        'pressure_amplitude', NaN, 'omega', NaN, 'q_omega', NaN, ...
        'description', '', 'opts', struct(), 'diagnostics', struct());
    cases = repmat(template, 1, 3);

    cases(1).name = 'case_01_small_amplitude_q_dominated';
    cases(1).q_amplitude = 2.0e-3;
    cases(1).v_amplitude = 2.0e-2;
    cases(1).v3_amplitude = 8.0e-3;
    cases(1).pressure_amplitude = 1.0e-2;
    cases(1).omega = 1.3;
    cases(1).q_omega = 1.5;
    cases(1).description = 'small smooth admissible Q signal with mild velocity';

    cases(2).name = 'case_02_velocity_dominated';
    cases(2).q_amplitude = 5.0e-4;
    cases(2).v_amplitude = 7.0e-2;
    cases(2).v3_amplitude = 3.0e-2;
    cases(2).pressure_amplitude = 4.0e-2;
    cases(2).omega = 1.7;
    cases(2).q_omega = 1.2;
    cases(2).description = 'small Q amplitude with stronger divergence-free velocity';

    cases(3).name = 'case_03_mixed_qv_coupled';
    cases(3).q_amplitude = 1.0e-3;
    cases(3).v_amplitude = 5.0e-2;
    cases(3).v3_amplitude = 2.0e-2;
    cases(3).pressure_amplitude = 3.0e-2;
    cases(3).omega = 1.9;
    cases(3).q_omega = 1.6;
    cases(3).description = 'mixed smooth Q and velocity amplitudes for coupled L2 checks';
end

function case_opts = options_for_case(base_opts, c)
    case_opts = base_opts;
    case_opts.manufactured_q_amplitude = c.q_amplitude;
    case_opts.manufactured_velocity_amplitude = c.v_amplitude;
    case_opts.manufactured_velocity_v3_amplitude = c.v3_amplitude;
    case_opts.manufactured_pressure_amplitude = c.pressure_amplitude;
    case_opts.manufactured_omega = c.omega;
    case_opts.manufactured_q_omega = c.q_omega;
    case_opts = BE2_default_options(case_opts);
end

function params = l2_default_params(dt)
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
end

function out = override_options(out, user_opts)
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
