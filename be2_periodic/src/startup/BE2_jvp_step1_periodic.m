function [Jw, terms] = BE2_jvp_step1_periodic(w, qv_new, qv_old, closure_old, ops, params, opts)
%BE2_JVP_STEP1_PERIODIC Analytic JVP for the startup-only first-order residual.
%   The derivative is with respect to qv_new = [q_new, v_tilde_new].  The old
%   state, pressure, and closure_old are fixed.  The action is assembled
%   analytically in this startup path.
    if nargin < 6 || isempty(params)
        params = struct();
    end
    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(w, qv_new, qv_old, closure_old, ops);

    dt = params.dt;
    rho_s = params.rho_s;
    eta = params.eta;

    [q_new, ~] = BE2_unpack_unknown_qv(qv_new, ops);
    [q_old, v_old] = BE2_unpack_unknown_qv(qv_old, ops);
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
        - dt .* DkappaN ...
        + dt .* Dadv_q;

    JRv = rho_s .* dv_tilde_new ...
        - dt .* DdivN ...
        - dt .* DdivKM4 ...
        + rho_s * dt .* Dadv_v ...
        - 2 * eta * dt .* Dvisc ...
        - dt .* DgradQ;

    Jw = BE2_pack_unknown_qv(JRQ, JRv);

    if nargout > 1
        terms = struct();
        terms.startup_only = true;
        terms.source = 'fft_first_order_startup_analytic_jvp';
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

function validate_inputs(w, qv_new, qv_old, closure_old, ops)
    expected = 8 * ops.Nx * ops.Ny;
    if ~isvector(w) || numel(w) ~= expected || ...
            ~isvector(qv_new) || numel(qv_new) ~= expected || ...
            ~isvector(qv_old) || numel(qv_old) ~= expected
        error('BE2_jvp_step1_periodic:InvalidVectorSize', ...
            'w, qv_new, and qv_old must have length 8*Nx*Ny.');
    end
    if ~isstruct(closure_old) || ~isfield(closure_old, 'M') || ...
            ~isfield(closure_old, 'N') || ~isfield(closure_old, 'M4')
        error('BE2_jvp_step1_periodic:InvalidClosure', ...
            'closure_old must contain M, N, and M4.');
    end
end
