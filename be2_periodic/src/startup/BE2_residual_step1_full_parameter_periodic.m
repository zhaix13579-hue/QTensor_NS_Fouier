function [R1, terms] = BE2_residual_step1_full_parameter_periodic( ...
    U_new, q_old, v_old, p_old, closure_old, ops, params, opts)
%BE2_RESIDUAL_STEP1_FULL_PARAMETER_PERIODIC Startup-only full-parameter residual.
%   U_new packs [q_new, v_tilde_new].  The old state, pressure, and closure
%   are fixed at step 0.  This residual is only for first-order step-1
%   startup and does not modify the second-order residual formulas.
    if nargin < 7 || isempty(params)
        params = struct();
    end
    if nargin < 8 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U_new, q_old, v_old, p_old, closure_old, ops);

    dt = params.dt;
    rho_s = params.rho_s;
    eta = params.eta;
    c = params.c;
    km4_coeff = params.c * params.zeta * params.I22 * params.dt / params.m0;

    [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_new, ops);

    mu_plus = BE2_mu_plus(q_new, ops, params, opts);
    mu_minus = BE2_mu_minus(q_old, ops, params, opts);

    M_mu_plus = BE2_apply_block5(closure_old.M, mu_plus);
    M_mu_minus = BE2_apply_block5(closure_old.M, mu_minus);
    kappaN_new = BE2_kappaTN_projection_periodic(v_tilde_new, closure_old, ops, params, opts);

    divN_mu_plus = BE2_div_N_mu_periodic(closure_old, mu_plus, ops, params, opts);
    divN_mu_minus = BE2_div_N_mu_periodic(closure_old, mu_minus, ops, params, opts);
    divKM4_new = BE2_div_kappaM4_periodic(v_tilde_new, closure_old, ops, params, opts);
    visc_new = BE2_div_sym_kappa_periodic(v_tilde_new, ops);
    gradp = BE2_pressure_gradient_periodic(p_old, ops);

    [q_old_x, q_old_y] = BE2_periodic_derivatives(q_old, ops);
    adv_q_new = advect_q_from_grad(v_tilde_new, q_old_x, q_old_y);
    adv_v_new = BE2_advect_vfield_periodic(v_old, v_tilde_new, ops);
    gradQ_mu_plus = BE2_gradQ_dot_mu_periodic(q_old, mu_plus, ops, params, opts);
    gradQ_mu_minus = BE2_gradQ_dot_mu_periodic(q_old, mu_minus, ops, params, opts);

    forcing = get_startup_forcing(opts, ops);

    RQ = q_new ...
        + dt .* M_mu_plus ...
        - c * dt .* kappaN_new ...
        + dt .* adv_q_new ...
        - q_old ...
        - dt .* M_mu_minus ...
        - dt .* forcing.f_Q;

    Rv = rho_s .* v_tilde_new ...
        - c * dt .* divN_mu_plus ...
        - km4_coeff .* divKM4_new ...
        + rho_s * dt .* adv_v_new ...
        - 2 * eta * dt .* visc_new ...
        - dt .* gradQ_mu_plus ...
        - rho_s .* v_old ...
        + dt .* gradp ...
        + c * dt .* divN_mu_minus ...
        + dt .* gradQ_mu_minus ...
        - dt .* forcing.f_v;

    R1 = BE2_pack_unknown_qv(RQ, Rv);

    if nargout > 1
        terms = struct();
        terms.startup_only = true;
        terms.source = 'full_parameter_first_order_startup';
        terms.formula = 'full-parameter first-order startup residual';
        terms.q_old = q_old;
        terms.v_old = v_old;
        terms.q_new = q_new;
        terms.v_tilde_new = v_tilde_new;
        terms.mu_plus = mu_plus;
        terms.mu_minus = mu_minus;
        terms.M_mu_plus = M_mu_plus;
        terms.M_mu_minus = M_mu_minus;
        terms.kappaN_new = kappaN_new;
        terms.divN_mu_plus = divN_mu_plus;
        terms.divN_mu_minus = divN_mu_minus;
        terms.divKM4_new = divKM4_new;
        terms.visc_new = visc_new;
        terms.gradp = gradp;
        terms.adv_q_new = adv_q_new;
        terms.adv_v_new = adv_v_new;
        terms.gradQ_mu_plus = gradQ_mu_plus;
        terms.gradQ_mu_minus = gradQ_mu_minus;
        terms.forcing = forcing;
        terms.closure_old_projection_count = closure_old.proj_info.projection_count;
        terms.dt = dt;
        terms.rho_s = rho_s;
        terms.eta = eta;
        terms.c = c;
        terms.zeta = params.zeta;
        terms.I22 = params.I22;
        terms.m0 = params.m0;
        terms.km4_coeff = km4_coeff;
    end
end

function forcing = get_startup_forcing(opts, ops)
    if isfield(opts, 'step1_forcing') && isstruct(opts.step1_forcing) && ...
            isfield(opts.step1_forcing, 'f_Q') && isfield(opts.step1_forcing, 'f_v')
        forcing = opts.step1_forcing;
    else
        forcing = struct();
        forcing.f_Q = zeros(ops.Ny, ops.Nx, 5);
        forcing.f_v = zeros(ops.Ny, ops.Nx, 3);
        forcing.model = 'unforced';
        forcing.t = NaN;
    end
end

function adv = advect_q_from_grad(v, qx, qy)
    adv = zeros(size(qx));
    for comp = 1:5
        adv(:, :, comp) = v(:, :, 1) .* qx(:, :, comp) ...
            + v(:, :, 2) .* qy(:, :, comp);
    end
end

function validate_inputs(U_new, q_old, v_old, p_old, closure_old, ops)
    expected = 8 * ops.Nx * ops.Ny;
    if ~isvector(U_new) || numel(U_new) ~= expected
        error('BE2_residual_step1_full_parameter_periodic:InvalidUnknown', ...
            'U_new must have length 8*Nx*Ny.');
    end
    if ~isequal(size(q_old), [ops.Ny, ops.Nx, 5])
        error('BE2_residual_step1_full_parameter_periodic:InvalidQOld', ...
            'q_old must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(v_old), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_step1_full_parameter_periodic:InvalidVOld', ...
            'v_old must be Ny-by-Nx-by-3.');
    end
    if ~ismatrix(p_old) || ~isequal(size(p_old), [ops.Ny, ops.Nx])
        error('BE2_residual_step1_full_parameter_periodic:InvalidPressure', ...
            'p_old must be Ny-by-Nx.');
    end
    required = {'M', 'N', 'M4', 'qbar_proj', 'proj_info'};
    for k = 1:numel(required)
        if ~isstruct(closure_old) || ~isfield(closure_old, required{k})
            error('BE2_residual_step1_full_parameter_periodic:InvalidClosure', ...
                'closure_old.%s is required.', required{k});
        end
    end
end
