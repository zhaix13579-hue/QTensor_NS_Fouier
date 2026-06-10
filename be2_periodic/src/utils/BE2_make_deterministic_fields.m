function fields = BE2_make_deterministic_fields(ops, params, opts, seed)
%BE2_MAKE_DETERMINISTIC_FIELDS Build fixed smooth periodic regression fields.
%   The generator is deterministic and does not read or alter MATLAB's global
%   random state.  seed only changes analytic phases and amplitudes.
    if nargin < 2 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 3 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    if nargin < 4 || isempty(seed)
        seed = 1;
    end

    phase = 0.137 * double(seed);
    amp = 1 + 0.05 * sin(0.73 * double(seed));

    fields = struct();
    fields.q_prev = smooth_q(ops, phase + 0.30, amp);
    fields.q_cur = smooth_q(ops, phase + 0.10, amp);
    fields.q_new = smooth_q(ops, phase - 0.20, amp);
    fields.v_prev = smooth_v(ops, phase + 0.25, amp);
    fields.v_cur = smooth_v(ops, phase + 0.05, amp);
    fields.v_tilde_new = smooth_v(ops, phase - 0.15, amp);
    fields.p_cur = smooth_pressure(ops, phase, amp);
    fields.U_new_vec = BE2_pack_unknown_qv(fields.q_new, fields.v_tilde_new);
end

function q = smooth_q(ops, phase, amp)
    X = ops.X;
    Y = ops.Y;
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 0.026 + amp * (0.0030 * sin(X + phase) + 0.0010 * cos(2 * Y - phase));
    q(:, :, 2) = 0.011 + amp * (0.0020 * cos(Y - 0.5 * phase) + 0.0008 * sin(2 * X + phase));
    q(:, :, 3) = amp * 0.0040 * sin(X + Y + 0.25 * phase);
    q(:, :, 4) = amp * 0.0030 * cos(X - Y + 0.5 * phase);
    q(:, :, 5) = amp * 0.0025 * sin(2 * X - Y - 0.25 * phase);
end

function v = smooth_v(ops, phase, amp)
    X = ops.X;
    Y = ops.Y;
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = amp * (0.070 * sin(X + phase) + 0.015 * cos(Y - phase));
    v(:, :, 2) = amp * (0.050 * cos(Y - 0.5 * phase) + 0.010 * sin(X + Y));
    v(:, :, 3) = amp * 0.030 * sin(X - Y + 0.25 * phase);
end

function p = smooth_pressure(ops, phase, amp)
    X = ops.X;
    Y = ops.Y;
    p = amp * (0.060 * sin(X + phase) + 0.035 * cos(2 * Y - 0.5 * phase) ...
        + 0.010 * sin(X - Y + phase));
    p = p - mean(p(:));
end
