function case_data = BE2_make_newton_step_summary_case(case_name, opts)
%BE2_MAKE_NEWTON_STEP_SUMMARY_CASE Build one-step Newton smoke summary fixture.
    if nargin < 1 || isempty(case_name)
        case_name = 'newton_step_summary_v1';
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    if ~strcmp(char(case_name), 'newton_step_summary_v1')
        error('BE2_make_newton_step_summary_case:UnknownCase', ...
            'unknown Newton step summary case "%s".', char(case_name));
    end

    [fields, ops, params, run_opts] = smooth_step_case(opts);
    [state_new, step_info] = BE2_step2_newton_smoke( ...
        fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, ...
        fields.p_cur, ops, params, run_opts);
    summary = BE2_step_summary_fixture(state_new, step_info, ops, params, run_opts);
    state_shift_ok = exact_state_shift_ok(state_new, fields);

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
    case_data.newton_iterations = summary.iterations;
    case_data.accepted_alpha_history = summary.accepted_alpha_history;
    case_data.gmres_relres = summary.gmres_relres;
    case_data.used_analytic_jvp = summary.used_analytic_jvp;
    case_data.div_before_projection = summary.div_before_projection;
    case_data.div_after_projection = summary.div_after_projection;
    case_data.div_reduction_ratio = summary.div_reduction_ratio;
    case_data.pressure_mean = summary.pressure_mean;
    case_data.q_min_lambda = summary.q_min_lambda;
    case_data.q_max_lambda = summary.q_max_lambda;
    case_data.q_distance_to_lower = summary.q_distance_to_lower;
    case_data.q_distance_to_upper = summary.q_distance_to_upper;
    case_data.q_admissible = summary.q_admissible;
    case_data.q_close_to_boundary = summary.q_close_to_boundary;
    case_data.state_shift_ok = state_shift_ok;
    case_data.fixture_hash_or_stable_id = 'newton_step_summary_v1_be2_periodic_round17';
end

function tf = exact_state_shift_ok(state_new, fields)
    tf = norm(state_new.q_prev(:) - fields.q_cur(:), inf) == 0 && ...
        norm(state_new.v_prev(:) - fields.v_cur(:), inf) == 0;
end

function [fields, ops, params, run_opts] = smooth_step_case(user_opts)
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    run_opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, ...
        'gmres_maxit', 30, 'newton_smoke_max_iter', 6, ...
        'newton_smoke_res_tol', 1.0e-10, 'q_boundary_warning_margin', 1.0e-3));
    run_opts = override_options(run_opts, user_opts);
    fields = BE2_make_deterministic_fields(ops, params, run_opts, 23);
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
        'newton_smoke_min_reduction', 'picard_max_iter', 'picard_res_tol', ...
        'picard_omega_q', 'picard_omega_v', 'picard_require_residual_decrease', ...
        'admissibility_margin', 'q_boundary_warning_margin'};
    out = struct();
    for k = 1:numel(names)
        if isfield(opts, names{k})
            out.(names{k}) = opts.(names{k});
        end
    end
end
