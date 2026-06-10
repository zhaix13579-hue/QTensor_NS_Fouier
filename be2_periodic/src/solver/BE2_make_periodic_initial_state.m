function state0 = BE2_make_periodic_initial_state(ops, params, opts)
%BE2_MAKE_PERIODIC_INITIAL_STATE Smooth periodic initial states for smoke runs.
%   These states are for production-candidate solver smoke tests, not for
%   physical conclusions.
    if nargin < 2 || isempty(params)
        params = struct();
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params); %#ok<NASGU>
    opts = BE2_make_periodic_solver_options(opts);
    X = ops.X;
    Y = ops.Y;

    switch string(opts.initial_case)
        case "case_01_near_isotropic_smooth"
            q = smooth_q(X, Y, 0.012, 0.45);
            v = smooth_divfree_v(ops, 0.03, 0.010);
        case "case_02_velocity_vortex_smooth"
            q = smooth_q(X, Y, 0.018, 0.60);
            v = smooth_divfree_v(ops, 0.08, 0.020);
        case "case_03_mixed_qv_smooth"
            q = smooth_q(X, Y, 0.026, 1.00);
            v = smooth_divfree_v(ops, 0.06, 0.018);
        case "stress_01_moderate_q_amplitude"
            q = smooth_q(X, Y, 0.055, 1.80);
            v = smooth_divfree_v(ops, 0.07, 0.020);
        case "stress_02_near_boundary_but_admissible_q"
            q = near_boundary_q(X, Y);
            v = smooth_divfree_v(ops, 0.04, 0.014);
        case "stress_03_velocity_vortex_stronger"
            q = smooth_q(X, Y, 0.026, 1.10);
            v = smooth_divfree_v(ops, 0.11, 0.030);
        case "invalid_q_for_failure"
            q = smooth_q(X, Y, 0.026, 1.00);
            q(:, :, 1) = 1.2;
            v = smooth_divfree_v(ops, 0.03, 0.010);
        otherwise
            error('BE2_make_periodic_initial_state:UnknownCase', ...
                'unknown initial_case "%s".', opts.initial_case);
    end

    p = 0.04 * sin(X + 0.31) + 0.02 * cos(2 * Y - 0.17);
    p = p - mean(p(:));
    [v, p, proj_info] = project_initial_velocity(v, p, ops, params);

    q_margin = BE2_q_margin_diagnostics(q, opts);
    if opts.stop_on_q_inadmissible && ~q_margin.is_admissible
        error('BE2_make_periodic_initial_state:QInadmissible', ...
            'initial q is not admissible for %s.', opts.initial_case);
    end

    state0 = struct();
    state0.q_prev = q;
    state0.q_cur = q;
    state0.v_prev = v;
    state0.v_cur = v;
    state0.p_cur = p;
    state0.t_cur = 0.0;
    state0.step = 0;
    state0.metadata = struct();
    state0.metadata.initial_case = opts.initial_case;
    state0.metadata.q_margin = q_margin;
    state0.metadata.initial_projection = proj_info;
    state0.metadata.production_candidate = true;
end

function q = smooth_q(X, Y, base, amp)
    q = zeros(size(X, 1), size(X, 2), 5);
    q(:, :, 1) = base + amp * (0.0030 * sin(X + 0.23) + 0.0010 * cos(2 * Y));
    q(:, :, 2) = 0.45 * base + amp * (0.0020 * cos(Y - 0.41) + 0.0008 * sin(2 * X));
    q(:, :, 3) = amp * 0.0030 * sin(X + Y + 0.37);
    q(:, :, 4) = amp * 0.0025 * cos(X - Y + 0.19);
    q(:, :, 5) = amp * 0.0020 * sin(2 * X - Y);
end

function v = smooth_divfree_v(ops, amp2, amp3)
    X = ops.X;
    Y = ops.Y;
    psi = amp2 * (sin(X + 0.11) .* sin(Y - 0.07) + ...
        0.35 * cos(2 * X - 0.13) .* sin(Y + 0.17));
    [psi_x, psi_y] = BE2_periodic_gradient(psi, ops);
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = psi_y;
    v(:, :, 2) = -psi_x;
    v(:, :, 3) = amp3 * sin(X - Y + 0.29);
end

function q = near_boundary_q(X, Y)
    q = zeros(size(X, 1), size(X, 2), 5);
    q(:, :, 1) = 0.70 + 0.0035 * sin(X + 0.13);
    q(:, :, 2) = 0.0025 * cos(Y - 0.21);
    q(:, :, 3) = 0.0015 * sin(X + Y);
    q(:, :, 4) = 0.0012 * cos(X - Y);
    q(:, :, 5) = 0.0010 * sin(2 * X - Y);
end

function [v_proj, p_proj, info] = project_initial_velocity(v, p, ops, params)
    params = BE2_default_params(params);
    [v_proj, p_proj, info] = BE2_project_velocity_second_order(v, p, ops, params);
    p_proj = p_proj - mean(p_proj(:));
end
