function [R_forced, terms] = BE2_residual_coupled_continuous_forced_experiment( ...
    U_vec, q_cur, q_prev, v_cur, v_prev, p_cur, forcing_mid, ops, params, opts)
%BE2_RESIDUAL_COUPLED_CONTINUOUS_FORCED_EXPERIMENT Simplified forced residual.
%   This experiment-only residual uses midpoint continuous forcing.  It does
%   not call or modify the production coupled residual.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts); %#ok<NASGU>
    validate_forcing(forcing_mid, U_vec, ops);

    [q_new, v_tilde_new] = BE2_unpack_unknown_qv(U_vec, ops);
    dt = params.dt;
    vbar = 1.5 .* v_cur - 0.5 .* v_prev;
    vmid = 0.5 .* (v_tilde_new + v_cur);
    adv_mid = BE2_advect_vfield_periodic(vbar, vmid, ops);
    gradp_cur = BE2_pressure_gradient_periodic(p_cur, ops);
    visc_mid = BE2_div_sym_kappa_periodic(vmid, ops);

    RQ = q_new - q_cur - dt .* forcing_mid.f_Q;
    Rv = params.rho_s .* (v_tilde_new - v_cur) ...
        + dt .* params.rho_s .* adv_mid ...
        + dt .* gradp_cur ...
        - dt .* params.eta .* visc_mid ...
        - dt .* forcing_mid.f_v;
    R_forced = BE2_pack_unknown_qv(RQ, Rv);

    if nargout > 1
        terms = struct();
        terms.experiment_only = true;
        terms.model = forcing_mid.model;
        terms.RQ_norm = norm(RQ(:), 2);
        terms.Rv_norm = norm(Rv(:), 2);
        terms.R_norm = norm(R_forced(:), 2);
        dt_f_Q = dt .* forcing_mid.f_Q;
        dt_f_v = dt .* forcing_mid.f_v;
        terms.forcing_Q_norm = norm(dt_f_Q(:), 2);
        terms.forcing_v_norm = norm(dt_f_v(:), 2);
        terms.adv_mid_norm = norm(adv_mid(:), 2);
        terms.gradp_cur_norm = norm(gradp_cur(:), 2);
        terms.visc_mid_norm = norm(visc_mid(:), 2);
    end
end

function validate_forcing(forcing_mid, U_vec, ops)
    if ~isstruct(forcing_mid) || ~isfield(forcing_mid, 'f_Q') || ...
            ~isfield(forcing_mid, 'f_v')
        error('BE2_residual_coupled_continuous_forced_experiment:InvalidForcing', ...
            'forcing_mid must contain f_Q and f_v.');
    end
    if numel(U_vec) ~= 8 * ops.Nx * ops.Ny
        error('BE2_residual_coupled_continuous_forced_experiment:InvalidU', ...
            'U_vec must have length 8*Nx*Ny.');
    end
    if ~isequal(size(forcing_mid.f_Q), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(forcing_mid.f_v), [ops.Ny, ops.Nx, 3])
        error('BE2_residual_coupled_continuous_forced_experiment:BadForcingShape', ...
            'forcing fields have incompatible shape.');
    end
end
