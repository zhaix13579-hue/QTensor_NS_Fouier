function deriv = BE2_manufactured_qv_time_derivatives(t, ops, params, opts)
%BE2_MANUFACTURED_QV_TIME_DERIVATIVES Analytic time derivatives for experiments.
    if nargin < 3 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end

    a = get_option(opts, 'manufactured_q_amplitude', 1.2e-2);
    omega_q = get_option(opts, 'manufactured_q_omega', ...
        get_option(opts, 'manufactured_omega', 1.7));
    A = get_option(opts, 'manufactured_velocity_amplitude', 0.07);
    A3 = get_option(opts, 'manufactured_velocity_v3_amplitude', 0.03);
    Ap = get_option(opts, 'manufactured_pressure_amplitude', 0.05);
    omega = get_option(opts, 'manufactured_omega', 1.7);

    X = ops.X;
    Y = ops.Y;
    cqt = cos(omega_q * t);
    sqt = sin(omega_q * t);
    cwt = cos(omega * t);
    swt = sin(omega * t);

    q_t = zeros(ops.Ny, ops.Nx, 5);
    q_t(:, :, 1) = -1.00 * a * omega_q * sqt .* sin(X) .* sin(Y);
    q_t(:, :, 2) =  0.80 * a * omega_q * cqt .* cos(X) .* sin(Y);
    q_t(:, :, 3) = -0.60 * a * omega_q * sqt .* sin(X) .* cos(Y);
    q_t(:, :, 4) =  0.50 * a * omega_q * cqt .* cos(X) .* cos(Y);
    q_t(:, :, 5) = -0.40 * a * omega_q * sqt .* sin(2 * X) .* sin(Y);

    q_tt = zeros(ops.Ny, ops.Nx, 5);
    q_tt(:, :, 1) = -1.00 * a * omega_q^2 * cqt .* sin(X) .* sin(Y);
    q_tt(:, :, 2) = -0.80 * a * omega_q^2 * sqt .* cos(X) .* sin(Y);
    q_tt(:, :, 3) = -0.60 * a * omega_q^2 * cqt .* sin(X) .* cos(Y);
    q_tt(:, :, 4) = -0.50 * a * omega_q^2 * sqt .* cos(X) .* cos(Y);
    q_tt(:, :, 5) = -0.40 * a * omega_q^2 * cqt .* sin(2 * X) .* sin(Y);

    v_t = zeros(ops.Ny, ops.Nx, 3);
    v_t(:, :, 1) = -A * omega * swt .* cos(Y) .* sin(X);
    v_t(:, :, 2) =  A * omega * swt .* sin(Y) .* cos(X);
    v_t(:, :, 3) =  A3 * omega * cwt .* sin(Y) .* cos(X);

    v_tt = zeros(ops.Ny, ops.Nx, 3);
    v_tt(:, :, 1) = -A * omega^2 * cwt .* cos(Y) .* sin(X);
    v_tt(:, :, 2) =  A * omega^2 * cwt .* sin(Y) .* cos(X);
    v_tt(:, :, 3) = -A3 * omega^2 * swt .* sin(Y) .* cos(X);

    p_t = Ap * omega * cwt .* cos(Y) .* sin(X);
    p_t = p_t - mean(p_t(:));

    p_tt = -Ap * omega^2 * swt .* cos(Y) .* sin(X);
    p_tt = p_tt - mean(p_tt(:));

    deriv = struct();
    deriv.t = t;
    deriv.q_t = q_t;
    deriv.v_t = v_t;
    deriv.p_t = p_t;
    deriv.q_tt_optional = q_tt;
    deriv.v_tt_optional = v_tt;
    deriv.p_tt_optional = p_tt;
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

