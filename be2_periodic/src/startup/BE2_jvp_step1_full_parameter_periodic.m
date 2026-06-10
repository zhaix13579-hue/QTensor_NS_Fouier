function [Jw, terms] = BE2_jvp_step1_full_parameter_periodic( ...
    w, U_new, q_old, v_old, p_old, closure_old, ops, params, opts)
%BE2_JVP_STEP1_FULL_PARAMETER_PERIODIC Analytic JVP for full-parameter startup.
%   The derivative is with respect to U_new = [q_new, v_tilde_new].  The old
%   state, pressure, closure, and optional manufactured forcing are fixed.
    if nargin < 8 || isempty(params)
        params = struct();
    end
    if nargin < 9 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(w, U_new, q_old, v_old, closure_old, ops);
    p_old = p_old; %#ok<NASGU>

    dt = params.dt;
    rho_s = params.rho_s;
    eta = params.eta;
    c = params.c;
    km4_coeff = params.c * params.zeta * params.I22 * params.dt / params.m0;

    [q_new, ~] = BE2_unpack_unknown_qv(U_new, ops);
    [dq_new, dv_tilde_new] = BE2_unpack_unknown_qv(w, ops);

    Dmu_plus = BE2_Dmu_plus_jvp(q_new, dq_new, ops, params, opts);
    M_Dmu_plus = BE2_apply_block5(closure_old.M, Dmu_plus);
    DkappaN = BE2_kappaTN_projection_periodic(dv_tilde_new, closure_old, ops, params, opts);

    DdivN = BE2_div_N_mu_periodic(closure_old, Dmu_plus, ops, params, opts);
    DdivKM4 = BE2_div_kappaM4_periodic(dv_tilde_new, closure_old, ops, params, opts);
    Dvisc = BE2_div_sym_kappa_periodic(dv_tilde_new, ops);
    Dadv_v = BE2_advect_vfield_periodic(v_old, dv_tilde_new, ops);

    [q_old_x, q_old_y] = BE2_periodic_derivatives(q_old, ops);
    Dadv_q = advect_q_from_grad(dv_tilde_new, q_old_x, q_old_y);
    DgradQ = BE2_gradQ_dot_mu_periodic(q_old, Dmu_plus, ops, params, opts);

    JRQ = dq_new ...
        + dt .* M_Dmu_plus ...
        - c * dt .* DkappaN ...
        + dt .* Dadv_q;

    JRv = rho_s .* dv_tilde_new ...
        - c * dt .* DdivN ...
        - km4_coeff .* DdivKM4 ...
        + rho_s * dt .* Dadv_v ...
        - 2 * eta * dt .* Dvisc ...
        - dt .* DgradQ;

    Jw = BE2_pack_unknown_qv(JRQ, JRv);

    if nargout > 1
        terms = struct();
        terms.startup_only = true;
        terms.source = 'full_parameter_first_order_startup_analytic_jvp';
        terms.Dmu_plus = Dmu_plus;
        terms.M_Dmu_plus = M_Dmu_plus;
        terms.DkappaN = DkappaN;
        terms.DdivN = DdivN;
        terms.DdivKM4 = DdivKM4;
        terms.Dvisc = Dvisc;
        terms.Dadv_q = Dadv_q;
        terms.Dadv_v = Dadv_v;
        terms.DgradQ = DgradQ;
        terms.dt = dt;
        terms.rho_s = rho_s;
        terms.eta = eta;
        terms.c = c;
        terms.zeta = params.zeta;
        terms.I22 = params.I22;
        terms.m0 = params.m0;
        terms.km4_coeff = km4_coeff;
        terms.used_analytic_jvp = true;
    end
end

function adv = advect_q_from_grad(v, qx, qy)
    adv = zeros(size(qx));
    for comp = 1:5
        adv(:, :, comp) = v(:, :, 1) .* qx(:, :, comp) ...
            + v(:, :, 2) .* qy(:, :, comp);
    end
end

function validate_inputs(w, U_new, q_old, v_old, closure_old, ops)
    expected = 8 * ops.Nx * ops.Ny;
    if ~isvector(w) || numel(w) ~= expected || ...
            ~isvector(U_new) || numel(U_new) ~= expected
        error('BE2_jvp_step1_full_parameter_periodic:InvalidVectorSize', ...
            'w and U_new must have length 8*Nx*Ny.');
    end
    if ~isequal(size(q_old), [ops.Ny, ops.Nx, 5])
        error('BE2_jvp_step1_full_parameter_periodic:InvalidQOld', ...
            'q_old must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(v_old), [ops.Ny, ops.Nx, 3])
        error('BE2_jvp_step1_full_parameter_periodic:InvalidVOld', ...
            'v_old must be Ny-by-Nx-by-3.');
    end
    if ~isstruct(closure_old) || ~isfield(closure_old, 'M') || ...
            ~isfield(closure_old, 'N') || ~isfield(closure_old, 'M4')
        error('BE2_jvp_step1_full_parameter_periodic:InvalidClosure', ...
            'closure_old must contain M, N, and M4.');
    end
end
