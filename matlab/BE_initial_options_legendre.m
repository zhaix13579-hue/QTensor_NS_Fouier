function opts = BE_initial_options_legendre(profile, opts)
%BE_INITIAL_OPTIONS_LEGENDRE  Defaults for reproducible initial profiles.
    if nargin < 1 || isempty(profile)
        profile = 'smooth';
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end

    profile = lower(strrep(char(profile), '-', '_'));

    opts = set_default(opts, 'seed', 0);
    opts = set_default(opts, 's0', 0.45);
    opts = set_default(opts, 'small_s', 1.0e-3);
    opts = set_default(opts, 'theta0', pi / 6);
    opts = set_default(opts, 'scalar_amplitude', 0.03);
    opts = set_default(opts, 'angle_amplitude', 0.12);
    opts = set_default(opts, 'noise_amplitude', 0.01);
    opts = set_default(opts, 'core_radius', 0.08);
    opts = set_default(opts, 'centers', []);
    opts = set_default(opts, 'charges', []);
    opts = set_default(opts, 'charge', 1);
    opts = set_default(opts, 'radius', 0.45);
    opts = set_default(opts, 'interface_width', 0.08);
    opts = set_default(opts, 'velocity_profile', '');
    opts = set_default(opts, 'velocity_amplitude', 0.01);
    opts = set_default(opts, 'velocity_modes', 3);
    opts = set_default(opts, 'random_modes', 4);
    opts = set_default(opts, 'project_initial_velocity', false);
    opts = set_default(opts, 'project_initial_dt', 1.0e-4);
    opts = set_default(opts, 'max_admissibility_backtracking', 10);
    opts = set_default(opts, 'beta0', 0.35);
    opts = set_default(opts, 'sigma', 0.45);
    opts = set_default(opts, 'spiral_alpha', 2.0);
    opts = set_default(opts, 'spiral_beta', 1.0);
    opts = set_default(opts, 's_inside', 0.45);
    opts = set_default(opts, 's_outside', 0.02);
    opts = set_default(opts, 'theta_left', 0.0);
    opts = set_default(opts, 'theta_right', pi / 2);

    if isempty(opts.velocity_profile)
        switch profile
            case {'smooth', 'stable', 'matlab_smooth_divfix'}
                opts.velocity_profile = 'smooth_stream';
            case 'taylor_green_velocity'
                opts.velocity_profile = 'taylor_green';
            case 'random_divfree_velocity'
                opts.velocity_profile = 'random_divfree';
            case 'zero_velocity'
                opts.velocity_profile = 'zero';
            otherwise
                opts.velocity_profile = 'zero';
        end
    end

    validateattributes(opts.seed, {'numeric'}, {'scalar', 'integer'});
    validateattributes(opts.s0, {'numeric'}, {'scalar', 'nonnegative'});
    validateattributes(opts.small_s, {'numeric'}, {'scalar', 'nonnegative'});
    validateattributes(opts.max_admissibility_backtracking, {'numeric'}, ...
        {'scalar', 'integer', 'nonnegative'});
    opts.profile = profile;
end

function s = set_default(s, name, value)
    if ~isfield(s, name) || isempty(s.(name))
        s.(name) = value;
    end
end
