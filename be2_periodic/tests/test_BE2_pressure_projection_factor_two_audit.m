function diag = test_BE2_pressure_projection_factor_two_audit()
%TEST_BE2_PRESSURE_PROJECTION_FACTOR_TWO_AUDIT Audit CN pressure factor.
    root = fileparts(fileparts(mfilename('fullpath')));
    path = fullfile(root, 'src', 'projection', 'BE2_project_velocity_second_order.m');
    txt = fileread(path);

    required = { ...
        'phi = (p_new - p_old)/2', ...
        'Delta phi = rho_s/dt * div(v_tilde)', ...
        'v_new = v_tilde - dt/rho_s * grad(phi)', ...
        'p_new = p_old + 2*phi', ...
        'rhs = (rho_s / dt) * div_before', ...
        'v_new(:, :, 1) = v_tilde(:, :, 1) - (dt / rho_s) * phi_x', ...
        'v_new(:, :, 2) = v_tilde(:, :, 2) - (dt / rho_s) * phi_y', ...
        'v_new(:, :, 3) = v_tilde(:, :, 3)', ...
        'p_new = p_old + 2 * phi', ...
        'p_new = p_new - mean(p_new(:))'};
    missing = {};
    for k = 1:numel(required)
        if ~contains(txt, required{k})
            missing{end + 1} = required{k}; %#ok<AGROW>
        end
    end
    if ~isempty(missing)
        error('test_BE2_pressure_projection_factor_two_audit:MissingFactor', ...
            'missing expected projection factor path: %s', strjoin(missing, '; '));
    end

    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1));
    fields = BE2_make_deterministic_fields(ops, params, BE2_default_options(), 12);
    p_old = fields.p_cur - mean(fields.p_cur(:));
    [v_new, p_new, proj_info] = BE2_project_velocity_second_order( ...
        fields.v_cur, p_old, ops, params);

    if abs(mean(p_new(:))) > 1.0e-10 || proj_info.v3_change_norm ~= 0
        error('test_BE2_pressure_projection_factor_two_audit:BadProjectionInvariant', ...
            'projection should keep pressure zero-mean and leave v3 unchanged.');
    end
    if any(~isfinite(v_new(:))) || any(~isfinite(p_new(:)))
        error('test_BE2_pressure_projection_factor_two_audit:NonFinite', ...
            'projection output must be finite.');
    end

    diag = struct();
    diag.checked_required_pattern_count = numel(required);
    diag.missing_required_pattern_count = numel(missing);
    diag.factor_two_present = contains(txt, 'p_new = p_old + 2 * phi');
    diag.div_before_norm = proj_info.div_before_norm;
    diag.div_after_norm = proj_info.div_after_norm;
    diag.pressure_mean = mean(p_new(:));
    diag.v3_change_norm = proj_info.v3_change_norm;
end
