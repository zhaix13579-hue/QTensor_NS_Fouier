function [q_old, p_old, meta] = initial_BE_dirichlet_legendre(ops, bc, profile, opts)
%INITIAL_BE_DIRICHLET_LEGENDRE  Reproducible initial data library.
%
% Usage remains backward compatible:
%   [q, p] = initial_BE_dirichlet_legendre(ops, bc, 'smooth');
%   [q, p, meta] = initial_BE_dirichlet_legendre(ops, bc, 'defect_pair_pm', opts);

    if nargin < 3 || isempty(profile)
        profile = 'smooth';
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end

    requested_profile = char(profile);
    profile = canonical_profile_name(profile);
    opts = BE_initial_options_legendre(profile, opts);

    n = ops.n;
    X = ops.X;
    Y = ops.Y;
    R = hypot(X, Y);

    s0 = min(max(opts.s0, 0), 0.60);
    theta0 = opts.theta0;
    Q_delta = [];
    backtracking_scale = 1.0;

    switch profile
        case {'smooth', 'matlab_smooth_divfix'}
            theta = theta0 + 0.05 * (sin(X) + 0.5 * sin(Y) + 0.25 * sin(X + Y));
            s = clamp_scalar_order(s0 + 0.02 * cos(2 * X) .* cos(Y));
            Q = q_from_theta_s(s, theta);

        case 'uniform'
            Q = q_from_theta_s(s0 * ones(n, n), theta0 * ones(n, n));

        case 'isotropic'
            Q = q_from_theta_s(opts.small_s * ones(n, n), theta0 * ones(n, n));

        case 'smooth_random_director'
            angle_noise = smooth_random_field(ops, opts.random_modes, opts.seed + 11);
            scalar_noise = smooth_random_field(ops, opts.random_modes, opts.seed + 12);
            theta = theta0 + opts.angle_amplitude * angle_noise;
            s = clamp_scalar_order(s0 + opts.scalar_amplitude * scalar_noise);
            Q = q_from_theta_s(s, theta);

        case 'small_noise_with_fixed_boundary'
            Q = smooth_base_q(ops, opts);
            Q_delta = random_q_perturbation(ops, opts.seed + 21, opts.random_modes) ...
                .* boundary_envelope(ops);

        case 'biaxial_perturbation'
            theta = theta0 + 0.04 * sin(X + Y);
            Q = q_from_theta_s(s0 * ones(n, n), theta);
            Q_delta = zeros(n, n, 5);
            e = boundary_envelope(ops);
            Q_delta(:, :, 2) = e .* smooth_random_field(ops, opts.random_modes, opts.seed + 31);
            Q_delta(:, :, 4) = e .* smooth_random_field(ops, opts.random_modes, opts.seed + 32);
            Q_delta(:, :, 5) = e .* smooth_random_field(ops, opts.random_modes, opts.seed + 33);

        case 'plus_half_defect'
            [cx, cy] = first_center(opts, [0, 0]);
            [theta, s] = defect_texture(ops, theta0, [0.5], [cx, cy], opts.core_radius, s0);
            Q = q_from_theta_s(s, theta);

        case 'minus_half_defect'
            [cx, cy] = first_center(opts, [0, 0]);
            [theta, s] = defect_texture(ops, theta0, [-0.5], [cx, cy], opts.core_radius, s0);
            Q = q_from_theta_s(s, theta);

        case 'defect_pair_pm'
            centers = opts.centers;
            if isempty(centers)
                centers = [-0.35, 0; 0.35, 0];
            end
            charges = opts.charges;
            if isempty(charges)
                charges = [0.5, -0.5];
            end
            [theta, s] = defect_texture(ops, theta0, charges, centers, opts.core_radius, s0);
            Q = q_from_theta_s(s, theta);

        case 'defect_pair_pp'
            centers = opts.centers;
            if isempty(centers)
                centers = [-0.35, 0; 0.35, 0];
            end
            charges = opts.charges;
            if isempty(charges)
                charges = [0.5, 0.5];
            end
            [theta, s] = defect_texture(ops, theta0, charges, centers, opts.core_radius, s0);
            Q = q_from_theta_s(s, theta);

        case 'integer_vortex'
            theta = theta0 + opts.charge * atan2(Y, X);
            s = scalar_core_regularized(ops, opts.core_radius, s0, [0, 0]);
            Q = q_from_theta_s(s, theta);

        case 'boundary_extension'
            bc_state = BE_dirichlet_state(ops, bc, 0);
            q_old = BE_apply_dirichlet_state(bc_state, bc_state, ops);
            p_old = zeros(n * n, 1);
            meta = make_initial_meta(requested_profile, profile, opts, 1.0);
            meta = BE_assert_initial_state_legendre(q_old, p_old, ops, bc, meta);
            return;

        case 'radial'
            theta = atan2(Y, X);
            Q = q_from_theta_s(s0 * ones(n, n), theta);

        case 'tangential'
            theta = atan2(Y, X) + pi / 2;
            Q = q_from_theta_s(s0 * ones(n, n), theta);

        case 'spiral'
            theta = theta0 + opts.spiral_beta * atan2(Y, X) + opts.spiral_alpha * R;
            Q = q_from_theta_s(s0 * ones(n, n), theta);

        case 'nematic_droplet'
            s = droplet_scalar(R, opts.radius, opts.interface_width, opts.s_inside, opts.s_outside);
            theta = theta0 * ones(n, n);
            Q = q_from_theta_s(clamp_scalar_order(s), theta);

        case 'isotropic_droplet'
            s = droplet_scalar(R, opts.radius, opts.interface_width, opts.s_outside, opts.s_inside);
            theta = theta0 * ones(n, n);
            Q = q_from_theta_s(clamp_scalar_order(s), theta);

        case 'stripe_interface'
            blend = 0.5 * (1 + tanh(X / max(opts.interface_width, eps)));
            theta = opts.theta_left + (opts.theta_right - opts.theta_left) * blend;
            s = clamp_scalar_order(s0 + opts.scalar_amplitude * tanh(Y / max(opts.interface_width, eps)));
            Q = q_from_theta_s(s, theta);

        case 'multi_domain'
            blend_x = 0.5 * (1 + tanh(X / max(opts.interface_width, eps)));
            blend_y = 0.5 * (1 + tanh(Y / max(opts.interface_width, eps)));
            theta = opts.theta_left + (opts.theta_right - opts.theta_left) * blend_x ...
                + opts.angle_amplitude * (blend_y - 0.5);
            s = clamp_scalar_order(s0 + opts.scalar_amplitude * (blend_x - 0.5) .* (blend_y - 0.5));
            Q = q_from_theta_s(s, theta);

        case 'escaped_3d'
            theta = atan2(Y, X);
            beta = opts.beta0 * exp(-(R .^ 2) / max(opts.sigma, eps) ^ 2);
            Q = BE_make_uniaxial_q(s0 * ones(n, n), ...
                cos(theta) .* cos(beta), sin(theta) .* cos(beta), sin(beta));

        case 'tilted_3d_random'
            theta = theta0 + opts.angle_amplitude * smooth_random_field(ops, opts.random_modes, opts.seed + 41);
            beta = opts.angle_amplitude * boundary_envelope(ops) ...
                .* smooth_random_field(ops, opts.random_modes, opts.seed + 42);
            Q = BE_make_uniaxial_q(s0 * ones(n, n), ...
                cos(theta) .* cos(beta), sin(theta) .* cos(beta), sin(beta));

        case {'taylor_green_velocity', 'random_divfree_velocity', 'zero_velocity'}
            Q = smooth_base_q(ops, opts);

        otherwise
            error('initial_BE_dirichlet_legendre:UnknownProfile', ...
                'Unknown initial profile: %s.', requested_profile);
    end

    V = velocity_profile_field(ops, opts);

    if ~isempty(Q_delta)
        [q_old, backtracking_scale] = apply_q_delta_with_backtracking(Q, Q_delta, V, ops, bc, opts);
    else
        q_old = BE_pack_state_legendre(Q, V);
        q_old = BE_apply_dirichlet_state(q_old, BE_dirichlet_state(ops, bc, 0), ops);
    end

    p_old = zeros(n * n, 1);

    if opts.project_initial_velocity
        bc_state = BE_dirichlet_state(ops, bc, 0);
        [q_old, p_old] = BE_pressure_project_legendre(q_old, p_old, ops, opts.project_initial_dt, 1, bc_state);
        q_old = BE_apply_dirichlet_state(q_old, bc_state, ops);
    end

    meta = make_initial_meta(requested_profile, profile, opts, backtracking_scale);
    meta = BE_assert_initial_state_legendre(q_old, p_old, ops, bc, meta);
end

function profile = canonical_profile_name(profile)
    profile = lower(strrep(char(profile), '-', '_'));
    switch profile
        case 'stable'
            profile = 'smooth';
        case 'uniform_theta'
            profile = 'uniform';
        case 'normal_like'
            profile = 'radial';
        case 'tangent_like'
            profile = 'tangential';
        case 'random_divfree'
            profile = 'random_divfree_velocity';
        case 'taylor_green'
            profile = 'taylor_green_velocity';
    end
end

function meta = make_initial_meta(requested_profile, profile, opts, backtracking_scale)
    catalog = BE_initial_profile_catalog();
    description = '';
    idx = find(strcmp({catalog.name}, profile), 1);
    if ~isempty(idx)
        description = catalog(idx).description;
    end

    meta = struct();
    meta.requested_profile = requested_profile;
    meta.profile = profile;
    meta.description = description;
    meta.opts = opts;
    meta.seed = opts.seed;
    meta.velocity_profile = opts.velocity_profile;
    meta.backtracking_scale = backtracking_scale;
end

function Q = smooth_base_q(ops, opts)
    X = ops.X;
    Y = ops.Y;
    theta = opts.theta0 + 0.05 * (sin(X) + 0.5 * sin(Y) + 0.25 * sin(X + Y));
    s = clamp_scalar_order(opts.s0 + 0.02 * cos(2 * X) .* cos(Y));
    Q = q_from_theta_s(s, theta);
end

function Q = q_from_theta_s(s, theta)
    Q = BE_make_uniaxial_q(s, cos(theta), sin(theta), zeros(size(theta)));
end

function s = clamp_scalar_order(s)
    s = min(0.60, max(0.0, s));
end

function e = boundary_envelope(ops)
    a = ops.Length / 2;
    scale = max(a ^ 4, eps);
    e = ((a ^ 2 - ops.X .^ 2) .* (a ^ 2 - ops.Y .^ 2) / scale) .^ 2;
end

function V = velocity_profile_field(ops, opts)
    n = ops.n;
    X = ops.X;
    Y = ops.Y;
    a = ops.Length / 2;
    e = (a ^ 2 - X .^ 2) .^ 2 .* (a ^ 2 - Y .^ 2) .^ 2;
    Av = opts.velocity_amplitude;

    switch canonical_velocity_profile(opts.velocity_profile)
        case 'zero'
            V = zeros(n, n, 3);
        case 'smooth_stream'
            psi = Av * e;
            V = BE_stream_velocity_legendre(psi, ops);
        case 'taylor_green'
            xi = pi * (X + a) / ops.Length;
            yi = pi * (Y + a) / ops.Length;
            psi = Av * e .* sin(xi) .* sin(yi);
            V = BE_stream_velocity_legendre(psi, ops);
        case 'random_divfree'
            psi = Av * e .* smooth_random_field(ops, opts.velocity_modes, opts.seed + 101);
            V = BE_stream_velocity_legendre(psi, ops);
        otherwise
            error('initial_BE_dirichlet_legendre:UnknownVelocityProfile', ...
                'Unknown velocity profile: %s.', opts.velocity_profile);
    end
end

function name = canonical_velocity_profile(name)
    name = lower(strrep(char(name), '-', '_'));
    switch name
        case {'none', 'stationary'}
            name = 'zero';
        case {'matlab_smooth_divfix', 'smooth'}
            name = 'smooth_stream';
        case {'random_divfree_velocity'}
            name = 'random_divfree';
        case {'taylor_green_velocity'}
            name = 'taylor_green';
    end
end

function [theta, s] = defect_texture(ops, theta0, charges, centers, core_radius, s0)
    X = ops.X;
    Y = ops.Y;
    theta = theta0 * ones(size(X));
    s = s0 * ones(size(X));

    for k = 1:numel(charges)
        cx = centers(k, 1);
        cy = centers(k, 2);
        theta = theta + charges(k) * atan2(Y - cy, X - cx);
        r = hypot(X - cx, Y - cy);
        s = s .* tanh(r / max(core_radius, eps)) .^ 2;
    end

    s = clamp_scalar_order(s);
end

function s = scalar_core_regularized(ops, core_radius, s0, center)
    r = hypot(ops.X - center(1), ops.Y - center(2));
    s = clamp_scalar_order(s0 * tanh(r / max(core_radius, eps)) .^ 2);
end

function [cx, cy] = first_center(opts, default_center)
    centers = opts.centers;
    if isempty(centers)
        centers = default_center;
    end
    cx = centers(1, 1);
    cy = centers(1, 2);
end

function s = droplet_scalar(R, radius, width, s_inside, s_outside)
    s = s_outside + 0.5 * (s_inside - s_outside) ...
        .* (1 + tanh((radius - R) / max(width, eps)));
end

function F = smooth_random_field(ops, modes, seed)
    X = ops.X;
    Y = ops.Y;
    a = ops.Length / 2;
    xi = pi * (X + a) / ops.Length;
    yi = pi * (Y + a) / ops.Length;

    old_rng = rng;
    cleanup = onCleanup(@() rng(old_rng));
    rng(double(seed), 'twister');

    F = zeros(size(X));
    modes = max(1, round(modes));
    for mx = 1:modes
        for my = 1:modes
            c = randn(4, 1) / (mx ^ 2 + my ^ 2);
            F = F + c(1) * sin(mx * xi) .* sin(my * yi) ...
                + c(2) * sin(mx * xi) .* cos(my * yi) ...
                + c(3) * cos(mx * xi) .* sin(my * yi) ...
                + c(4) * cos(mx * xi) .* cos(my * yi);
        end
    end

    m = max(abs(F(:)));
    if m > 0
        F = F / m;
    end
    clear cleanup;
end

function Q_delta = random_q_perturbation(ops, seed, modes)
    Q_delta = zeros(ops.n, ops.n, 5);
    for comp = 1:5
        Q_delta(:, :, comp) = smooth_random_field(ops, modes, seed + comp);
    end
end

function [q_old, accepted_scale] = apply_q_delta_with_backtracking(Q, Q_delta, V, ops, bc, opts)
    bc_state = BE_dirichlet_state(ops, bc, 0);
    accepted_scale = opts.noise_amplitude;

    for attempt = 0:opts.max_admissibility_backtracking
        scale = opts.noise_amplitude * 0.5 ^ attempt;
        q_old = BE_pack_state_legendre(Q + scale * Q_delta, V);
        q_old = BE_apply_dirichlet_state(q_old, bc_state, ops);
        if all(isfinite(q_old)) && Quasi_entropy2_Flag(q_old, ops.n) == 1
            accepted_scale = scale;
            return;
        end
    end

    error('initial_BE_dirichlet_legendre:AdmissibilityBacktrackingFailed', ...
        'Initial profile violates admissibility; reduce opts.noise_amplitude.');
end
