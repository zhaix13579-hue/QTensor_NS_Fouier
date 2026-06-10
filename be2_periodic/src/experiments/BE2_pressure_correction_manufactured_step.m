function out = BE2_pressure_correction_manufactured_step(tn, dt, ops, params, opts)
%BE2_PRESSURE_CORRECTION_MANUFACTURED_STEP Exact-data projection audit.
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    params.dt = dt;
    opts = BE2_default_options(opts);

    sol_n = BE2_manufactured_velocity_solution(tn, ops, params, opts);
    sol_np1 = BE2_manufactured_velocity_solution(tn + dt, ops, params, opts);
    dp = sol_np1.p - sol_n.p;
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);

    v_tilde = sol_np1.v;
    v_tilde(:, :, 1) = v_tilde(:, :, 1) + dt / (2 * params.rho_s) * dpx;
    v_tilde(:, :, 2) = v_tilde(:, :, 2) + dt / (2 * params.rho_s) * dpy;

    [v_new, p_new, proj_info] = BE2_project_velocity_second_order( ...
        v_tilde, sol_n.p, ops, params);
    err = BE2_manufactured_velocity_error_norms(v_new, p_new, sol_np1, ...
        ops, params, opts);
    div_tilde = BE2_periodic_divergence(v_tilde, ops);

    out = struct();
    out.tn = tn;
    out.dt = dt;
    out.sol_n = sol_n;
    out.sol_np1 = sol_np1;
    out.v_tilde = v_tilde;
    out.v_new = v_new;
    out.p_new = p_new;
    out.proj_info = proj_info;
    out.error = err;
    out.div_vtilde_l2 = rms_norm(div_tilde);
    out.div_vprojected_l2 = err.div_v_l2;
    out.pressure_mean = mean(p_new(:));
end

function value = rms_norm(x)
    value = sqrt(mean(x(:).^2));
end
