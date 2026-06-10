function diag = test_BE2_residual_parameter_sensitivity()
%TEST_BE2_RESIDUAL_PARAMETER_SENSITIVITY Ensure residual responds to parameters.
    case_data = load_case('BE2_residual_regression_case_v1.mat');
    ops = BE2_periodic_operators(case_data.Nx, case_data.Ny, 2*pi, 2*pi);
    opts = BE2_default_options(case_data.opts_relevant);

    R_base = evaluate(case_data, ops, opts, case_data.params);
    changes = struct();
    changes.dt = residual_change(case_data, ops, opts, case_data.params, 'dt', 1.35);
    changes.c = residual_change(case_data, ops, opts, case_data.params, 'c', 1.25);
    changes.eta = residual_change(case_data, ops, opts, case_data.params, 'eta', 1.40);
    changes.rho_s = residual_change(case_data, ops, opts, case_data.params, 'rho_s', 0.80);
    changes.zeta = residual_change(case_data, ops, opts, case_data.params, 'zeta', 1.50);

    names = fieldnames(changes);
    for k = 1:numel(names)
        value = changes.(names{k});
        if ~isfinite(value) || value <= 1e-10
            error('test_BE2_residual_parameter_sensitivity:NoSensitivity', ...
                'residual did not respond detectably to %s; change %.16e.', names{k}, value);
        end
    end

    diag = struct();
    diag.base_R_norm = norm(R_base(:), 2);
    diag.dt_relative_change = changes.dt;
    diag.c_relative_change = changes.c;
    diag.eta_relative_change = changes.eta;
    diag.rho_s_relative_change = changes.rho_s;
    diag.zeta_relative_change = changes.zeta;
end

function change = residual_change(case_data, ops, opts, params, name, scale)
    params2 = params;
    params2.(name) = params2.(name) * scale;
    R_base = evaluate(case_data, ops, opts, params);
    R_changed = evaluate(case_data, ops, opts, params2);
    if any(~isfinite(R_changed(:)))
        error('test_BE2_residual_parameter_sensitivity:NonFinite', ...
            'changed residual for %s contains NaN/Inf.', name);
    end
    change = norm(R_changed(:) - R_base(:), 2) / max(1, norm(R_base(:), 2));
end

function R = evaluate(case_data, ops, opts, params)
    R = BE2_residual_coupled_second_order_periodic( ...
        case_data.U_new_vec, case_data.q_cur, case_data.q_prev, ...
        case_data.v_cur, case_data.v_prev, case_data.p_cur, ops, params, opts);
end

function case_data = load_case(filename)
    fixture_path = fullfile(fileparts(mfilename('fullpath')), 'fixtures', filename);
    s = load(fixture_path, 'case_data');
    case_data = s.case_data;
end
