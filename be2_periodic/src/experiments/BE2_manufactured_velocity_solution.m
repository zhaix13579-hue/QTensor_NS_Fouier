function sol = BE2_manufactured_velocity_solution(t, ops, params, opts)
%BE2_MANUFACTURED_VELOCITY_SOLUTION Smooth periodic exact v/p fields.
    if nargin < 3 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    A = get_option(opts, 'manufactured_velocity_amplitude', 0.07);
    A3 = get_option(opts, 'manufactured_velocity_v3_amplitude', 0.03);
    Ap = get_option(opts, 'manufactured_pressure_amplitude', 0.05);
    omega = get_option(opts, 'manufactured_omega', 1.7);

    x = reshape(ops.x, 1, ops.Nx);
    y = reshape(ops.y, ops.Ny, 1);
    sx = sin(x);
    cx = cos(x);
    sy = sin(y);
    cy = cos(y);
    cwt = cos(omega * t);
    swt = sin(omega * t);

    psi = A * cwt .* sy .* sx;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = A * cwt .* cy .* sx;
    v(:, :, 2) = -A * cwt .* sy .* cx;
    v(:, :, 3) = A3 * swt .* sy .* cx;

    p = Ap * swt .* cy .* sx;
    p = p - mean(p(:));

    gradp = zeros(ops.Ny, ops.Nx, 3);
    gradp(:, :, 1) = Ap * swt .* cy .* cx;
    gradp(:, :, 2) = -Ap * swt .* sy .* sx;

    div_v = BE2_periodic_divergence(v, ops);
    [px, py] = BE2_periodic_gradient(p, ops);

    sol = struct();
    sol.t = t;
    sol.v = v;
    sol.p = p;
    sol.psi = psi;
    sol.gradp = gradp;
    sol.gradp_spectral = cat(3, px, py, zeros(ops.Ny, ops.Nx));
    sol.div_v = div_v;
    sol.div_v_l2 = rms_norm(div_v);
    sol.pressure_mean = mean(p(:));
    sol.amplitudes = struct('velocity', A, 'v3', A3, 'pressure', Ap, ...
        'omega', omega);
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = rms_norm(x)
    value = sqrt(mean(x(:).^2));
end
