function exact = BE2_manufactured_qv_solution(t, ops, params, opts)
%BE2_MANUFACTURED_QV_SOLUTION Smooth exact Q/v/p fields for experiments.
%   This helper is experiment-only.  It does not modify residuals, JVPs, or
%   solver state.
    if nargin < 3 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);

    a = get_option(opts, 'manufactured_q_amplitude', 1.2e-2);
    omega_q = get_option(opts, 'manufactured_q_omega', ...
        get_option(opts, 'manufactured_omega', 1.7));

    X = ops.X;
    Y = ops.Y;
    cqt = cos(omega_q * t);
    sqt = sin(omega_q * t);

    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 1.00 * a * cqt .* sin(X) .* sin(Y);
    q(:, :, 2) = 0.80 * a * sqt .* cos(X) .* sin(Y);
    q(:, :, 3) = 0.60 * a * cqt .* sin(X) .* cos(Y);
    q(:, :, 4) = 0.50 * a * sqt .* cos(X) .* cos(Y);
    q(:, :, 5) = 0.40 * a * cqt .* sin(2 * X) .* sin(Y);

    vsol = BE2_manufactured_velocity_solution(t, ops, params, opts);
    margin = BE2_q_margin_diagnostics(q, opts);

    exact = struct();
    exact.t = t;
    exact.q = q;
    exact.v = vsol.v;
    exact.p = vsol.p;
    exact.gradp = vsol.gradp;
    exact.gradp_spectral = vsol.gradp_spectral;
    exact.v_tilde_optional = [];
    exact.q_margin = margin;
    exact.div_v = vsol.div_v;
    exact.div_v_l2 = vsol.div_v_l2;
    exact.pressure_mean = vsol.pressure_mean;
    exact.amplitudes = vsol.amplitudes;
    exact.amplitudes.q = a;
    exact.amplitudes.q_omega = omega_q;
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
