function vdiag = BE2_velocity_error_diagnostics(state_num, state_ref, ops, params, opts)
%BE2_VELOCITY_ERROR_DIAGNOSTICS Componentwise velocity diagnostics.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_state(state_num, ops);
    validate_state(state_ref, ops);

    dv = state_num.v_cur - state_ref.v_cur;
    [dvx, dvy] = BE2_periodic_derivatives(dv, ops);
    div_num = BE2_periodic_divergence(state_num.v_cur, ops);
    div_ref = BE2_periodic_divergence(state_ref.v_cur, ops);
    vort_num = vorticity_z(state_num.v_cur, ops);
    vort_ref = vorticity_z(state_ref.v_cur, ops);
    comp_l2 = component_l2(dv);
    [~, imax] = max(comp_l2);
    labels = {'v1', 'v2', 'v3'};

    vdiag = struct();
    vdiag.v_l2 = rms_norm(dv);
    vdiag.v_linf = max(abs(dv(:)));
    vdiag.v1_l2 = comp_l2(1);
    vdiag.v2_l2 = comp_l2(2);
    vdiag.v3_l2 = comp_l2(3);
    vdiag.div_v_l2 = rms_norm(div_num);
    vdiag.div_v_linf = max(abs(div_num(:)));
    vdiag.div_error_l2 = rms_norm(div_num - div_ref);
    vdiag.curl_or_vorticity_l2 = rms_norm(vort_num - vort_ref);
    vdiag.grad_v_l2 = sqrt(rms_norm(dvx)^2 + rms_norm(dvy)^2);
    vdiag.v_mean_error = squeeze(mean(mean(dv, 1), 2)).';
    vdiag.v_mean_error_l2 = norm(vdiag.v_mean_error, 2);
    vdiag.v_component_errors_l2 = comp_l2;
    vdiag.v_component_dominance = labels{imax};
end

function values = component_l2(v)
    values = zeros(1, 3);
    for k = 1:3
        values(k) = rms_norm(v(:, :, k));
    end
end

function vort = vorticity_z(v, ops)
    [v1x, v1y] = BE2_periodic_derivatives(v(:, :, 1), ops);
    [v2x, ~] = BE2_periodic_derivatives(v(:, :, 2), ops);
    vort = v2x - v1y;
    %#ok<NASGU> v1x is intentionally unused; both derivatives are computed through the common helper.
end

function n = rms_norm(x)
    n = sqrt(mean(x(:).^2));
end

function validate_state(s, ops)
    if ~isstruct(s) || ~isfield(s, 'v_cur') || ...
            ~isequal(size(s.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_velocity_error_diagnostics:BadVelocityShape', ...
            'state must contain v_cur with shape Ny-by-Nx-by-3.');
    end
end
