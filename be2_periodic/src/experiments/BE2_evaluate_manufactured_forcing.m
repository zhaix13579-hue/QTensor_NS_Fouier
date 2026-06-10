function forcing = BE2_evaluate_manufactured_forcing(tn, dt, ops, params, opts)
%BE2_EVALUATE_MANUFACTURED_FORCING Discrete exact forcing for experiments.
%   Defines forcing.R as the existing coupled residual evaluated at exact
%   manufactured history and exact [q_new, v_tilde_new].
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    params.dt = dt;
    opts = BE2_default_options(opts);

    exact_prev = BE2_manufactured_qv_solution(tn - dt, ops, params, opts);
    exact_cur = BE2_manufactured_qv_solution(tn, ops, params, opts);
    exact_new = BE2_manufactured_qv_solution(tn + dt, ops, params, opts);

    dp = exact_new.p - exact_cur.p;
    [dpx, dpy] = BE2_periodic_gradient(dp, ops);
    v_tilde_new = exact_new.v;
    v_tilde_new(:, :, 1) = v_tilde_new(:, :, 1) + dt / (2 * params.rho_s) * dpx;
    v_tilde_new(:, :, 2) = v_tilde_new(:, :, 2) + dt / (2 * params.rho_s) * dpy;

    U_exact = BE2_pack_unknown_qv(exact_new.q, v_tilde_new);
    [R_exact, terms_exact] = BE2_residual_coupled_second_order_periodic( ...
        U_exact, exact_cur.q, exact_prev.q, exact_cur.v, exact_prev.v, ...
        exact_cur.p, ops, params, opts);
    [RQ, Rv] = BE2_unpack_unknown_qv(R_exact, ops);

    [v_projected, p_projected, proj_info] = BE2_project_velocity_second_order( ...
        v_tilde_new, exact_cur.p, ops, params);
    projection_error = BE2_manufactured_velocity_error_norms( ...
        v_projected, p_projected, exact_new, ops, params, opts);

    forcing = struct();
    forcing.experiment_only = true;
    forcing.tn = tn;
    forcing.dt = dt;
    forcing.R = R_exact(:);
    forcing.RQ = RQ;
    forcing.Rv = Rv;
    forcing.R_norm = norm(R_exact(:), 2);
    forcing.RQ_norm = norm(RQ(:), 2);
    forcing.Rv_norm = norm(Rv(:), 2);
    forcing.U_exact = U_exact(:);
    forcing.q_prev_exact = exact_prev.q;
    forcing.q_cur_exact = exact_cur.q;
    forcing.q_new_exact = exact_new.q;
    forcing.v_prev_exact = exact_prev.v;
    forcing.v_cur_exact = exact_cur.v;
    forcing.v_tilde_new_exact = v_tilde_new;
    forcing.v_new_exact = exact_new.v;
    forcing.p_cur_exact = exact_cur.p;
    forcing.p_new_exact = exact_new.p;
    forcing.exact_prev = exact_prev;
    forcing.exact_cur = exact_cur;
    forcing.exact_new = exact_new;
    forcing.terms_exact = terms_exact;
    forcing.projection_v_new = v_projected;
    forcing.projection_p_new = p_projected;
    forcing.proj_info = proj_info;
    forcing.projection_error = projection_error;
    forcing.q_margin = exact_new.q_margin;
end
