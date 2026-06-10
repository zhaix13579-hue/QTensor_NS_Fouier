function err = BE2_manufactured_velocity_error_norms(v_num, p_num, sol_ref, ops, params, opts)
%BE2_MANUFACTURED_VELOCITY_ERROR_NORMS Gauge-aware velocity/projection errors.
    if nargin < 5 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    validate_inputs(v_num, p_num, sol_ref, ops);

    dv = v_num - sol_ref.v;
    div_num = BE2_periodic_divergence(v_num, ops);
    perr = BE2_pressure_error_diagnostics(p_num, sol_ref.p, ops, params, opts);

    err = struct();
    err.v_l2 = rms_norm(dv);
    err.v_linf = max(abs(dv(:)));
    err.v1_l2 = rms_norm(dv(:, :, 1));
    err.v2_l2 = rms_norm(dv(:, :, 2));
    err.v3_l2 = rms_norm(dv(:, :, 3));
    err.div_v_l2 = rms_norm(div_num);
    err.div_v_linf = max(abs(div_num(:)));
    err.p_zero_mean_l2 = perr.zero_mean_l2;
    err.p_zero_mean_linf = perr.zero_mean_linf;
    err.gradp_l2 = perr.gradient_l2;
    err.gradp_linf = perr.gradient_linf;
    err.pressure_diagnostics = perr;
end

function validate_inputs(v_num, p_num, sol_ref, ops)
    if ~isequal(size(v_num), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(sol_ref.v), [ops.Ny, ops.Nx, 3])
        error('BE2_manufactured_velocity_error_norms:BadVelocityShape', ...
            'velocity fields must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(p_num), [ops.Ny, ops.Nx]) || ...
            ~isequal(size(sol_ref.p), [ops.Ny, ops.Nx])
        error('BE2_manufactured_velocity_error_norms:BadPressureShape', ...
            'pressure fields must be Ny-by-Nx.');
    end
end

function value = rms_norm(x)
    value = sqrt(mean(x(:).^2));
end
