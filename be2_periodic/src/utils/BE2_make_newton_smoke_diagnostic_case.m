function case_data = BE2_make_newton_smoke_diagnostic_case(case_name, opts)
%BE2_MAKE_NEWTON_SMOKE_DIAGNOSTIC_CASE Build high-level Newton smoke fixture data.
    if nargin < 1 || isempty(case_name)
        case_name = 'smooth_newton_smoke_v1';
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end

    switch char(case_name)
        case 'smooth_newton_smoke_v1'
            [ops, params, run_opts, U0, q_cur, q_prev, v_cur, v_prev, p_cur] = ...
                smooth_case(opts);
            stable_id = 'smooth_newton_smoke_v1_be2_periodic_round14';
        case 'projection_stress_newton_smoke_v1'
            [ops, params, run_opts, U0, q_cur, q_prev, v_cur, v_prev, p_cur] = ...
                projection_stress_case(opts);
            stable_id = 'projection_stress_newton_smoke_v1_be2_periodic_round14';
        otherwise
            error('BE2_make_newton_smoke_diagnostic_case:UnknownCase', ...
                'unknown Newton smoke diagnostic case "%s".', char(case_name));
    end

    [~, solve_info] = BE2_newton_smoke_solve( ...
        U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, run_opts);
    summary = BE2_newton_smoke_diagnostics_summary(solve_info, run_opts);

    case_data = struct();
    case_data.version = 1;
    case_data.case_name = char(case_name);
    case_data.Nx = ops.Nx;
    case_data.Ny = ops.Ny;
    case_data.dt = params.dt;
    case_data.params_relevant = relevant_params(params);
    case_data.opts_relevant = relevant_options(run_opts);
    case_data.initial_residual_norm = summary.initial_residual_norm;
    case_data.final_residual_norm = summary.final_residual_norm;
    case_data.residual_reduction_ratio = summary.residual_reduction_ratio;
    case_data.iterations = summary.iterations;
    case_data.converged = summary.converged;
    case_data.reason = summary.reason;
    case_data.residual_norms = summary.residual_norms;
    case_data.alpha_history = summary.alpha_history;
    case_data.gmres_flags = summary.gmres_flags;
    case_data.gmres_relres = summary.gmres_relres;
    case_data.gmres_iters = summary.gmres_iters;
    case_data.q_min_lambda_history = summary.q_min_lambda_history;
    case_data.q_max_lambda_history = summary.q_max_lambda_history;
    case_data.q_min_distance_to_lower_history = summary.q_min_distance_to_lower_history;
    case_data.q_min_distance_to_upper_history = summary.q_min_distance_to_upper_history;
    case_data.q_num_violations_history = summary.q_num_violations_history;
    case_data.used_analytic_jvp = summary.used_analytic_jvp;
    case_data.fixture_hash_or_stable_id = stable_id;
end

function [ops, params, run_opts, U0, q_cur, q_prev, v_cur, v_prev, p_cur] = smooth_case(user_opts)
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    run_opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3));
    run_opts = override_options(run_opts, user_opts);
    fields = BE2_make_deterministic_fields(ops, params, run_opts, 23);
    U0 = BE2_initial_guess_second_order( ...
        fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ops, params, run_opts);
    q_cur = fields.q_cur;
    q_prev = fields.q_prev;
    v_cur = fields.v_cur;
    v_prev = fields.v_prev;
    p_cur = fields.p_cur;
end

function [ops, params, run_opts, U0, q_cur, q_prev, v_cur, v_prev, p_cur] = projection_stress_case(user_opts)
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    fixture_path = fullfile(root, 'tests', 'fixtures', 'BE2_residual_projection_stress_case_v1.mat');
    s = load(fixture_path, 'case_data');
    base = s.case_data;
    ops = BE2_periodic_operators(base.Nx, base.Ny, 2*pi, 2*pi);
    params = BE2_default_params(base.params);
    run_opts = BE2_default_options(base.opts_relevant);
    run_opts.gmres_tol = 1.0e-6;
    run_opts.gmres_maxit = 30;
    run_opts.newton_smoke_max_iter = 3;
    run_opts.newton_smoke_res_tol = 1.0e-10;
    run_opts.q_boundary_warning_margin = 1.0e-3;
    run_opts = override_options(run_opts, user_opts);
    U0 = base.U_new_vec;
    q_cur = base.q_cur;
    q_prev = base.q_prev;
    v_cur = base.v_cur;
    v_prev = base.v_prev;
    p_cur = base.p_cur;
end

function out = override_options(out, user_opts)
    if isempty(user_opts)
        return;
    end
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
end

function out = relevant_params(params)
    names = {'dt', 'rho_s', 'eta', 'c', 'zeta', 'I22', 'm0', ...
        'c02', 'c21', 'c22', 'c24'};
    out = struct();
    for k = 1:numel(names)
        out.(names{k}) = params.(names{k});
    end
end

function out = relevant_options(opts)
    names = {'radau_nq', 'epsilon_projection', 'closure_diagnostics', ...
        'debug_c24_zero', 'gmres_restart', 'gmres_tol', 'gmres_maxit', ...
        'newton_min_alpha', 'newton_max_line_search', 'newton_armijo_c', ...
        'newton_require_residual_decrease', 'newton_smoke_max_iter', ...
        'newton_smoke_res_tol', 'newton_smoke_require_monotone', ...
        'newton_smoke_min_reduction', 'admissibility_margin', ...
        'q_boundary_warning_margin'};
    out = struct();
    for k = 1:numel(names)
        if isfield(opts, names{k})
            out.(names{k}) = opts.(names{k});
        end
    end
end
