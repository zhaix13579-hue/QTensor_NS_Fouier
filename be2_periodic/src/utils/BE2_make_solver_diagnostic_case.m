function case_data = BE2_make_solver_diagnostic_case(case_name, opts)
%BE2_MAKE_SOLVER_DIAGNOSTIC_CASE Build fixed small solver diagnostic fixtures.
%   The fixture stores scalar diagnostics, not a full solver trajectory.
    if nargin < 1 || isempty(case_name)
        case_name = 'picard_smoke_v1';
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end

    switch char(case_name)
        case 'picard_smoke_v1'
            [ops, params, solve_opts, fields] = picard_case(opts);
        otherwise
            error('BE2_make_solver_diagnostic_case:UnknownCase', ...
                'unknown solver diagnostic case "%s".', char(case_name));
    end

    U0 = BE2_initial_guess_second_order( ...
        fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ops, params, solve_opts);
    [state_new, step_info] = BE2_step2_picard_smoke( ...
        fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, fields.p_cur, ...
        ops, params, solve_opts);

    [q_sol, ~] = BE2_unpack_unknown_qv(BE2_pack_unknown_qv(state_new.q_cur, state_new.v_tilde_new), ops);
    q_info = BE2_qfield_admissibility_diagnostics(q_sol, solve_opts);

    case_data = struct();
    case_data.version = 1;
    case_data.case_name = char(case_name);
    case_data.Nx = ops.Nx;
    case_data.Ny = ops.Ny;
    case_data.dt = params.dt;
    case_data.params_relevant = relevant_params(params);
    case_data.opts_relevant = relevant_options(solve_opts);
    case_data.initial_residual_norm = step_info.solve_info.initial_residual_norm;
    case_data.final_residual_norm = step_info.solve_info.final_residual_norm;
    case_data.residual_reduction_ratio = step_info.solve_info.final_residual_norm ...
        / step_info.solve_info.initial_residual_norm;
    case_data.iterations = step_info.solve_info.iterations;
    case_data.converged = step_info.solve_info.converged;
    case_data.min_alpha = min_or_nan(step_info.solve_info.alpha_history);
    case_data.q_min_lambda_final = q_info.min_lambda;
    case_data.q_max_lambda_final = q_info.max_lambda;
    case_data.div_before_projection = step_info.div_before_projection;
    case_data.div_after_projection = step_info.div_after_projection;
    case_data.div_reduction_ratio = step_info.div_after_projection ...
        / max(1e-30, step_info.div_before_projection);
    case_data.pressure_mean = mean(state_new.p_cur(:));
    case_data.fixture_hash_or_timestamp_free_id = 'picard_smoke_v1_fixed_case';
    case_data.U0_norm = norm(U0(:), 2);
end

function [ops, params, opts, fields] = picard_case(user_opts)
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.2, ...
        'eta', 0.8, 'c', 0.7, 'zeta', 1.0, 'I22', 0.9, 'm0', 1.3, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
        'closure_diagnostics', true, 'picard_max_iter', 8, ...
        'picard_omega_q', 0.05, 'picard_omega_v', 0.05, ...
        'picard_res_tol', 1e-10, 'admissibility_margin', 1e-10));
    opts = merge_options(opts, user_opts);
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
end

function out = merge_options(base, override)
    out = base;
    names = fieldnames(override);
    for k = 1:numel(names)
        out.(names{k}) = override.(names{k});
    end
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
        'picard_max_iter', 'picard_omega_q', 'picard_omega_v', ...
        'picard_res_tol', 'picard_require_residual_decrease', ...
        'picard_min_alpha', 'picard_max_line_search', 'admissibility_margin'};
    out = struct();
    for k = 1:numel(names)
        out.(names{k}) = opts.(names{k});
    end
end

function value = min_or_nan(x)
    if isempty(x)
        value = NaN;
    else
        value = min(x(:));
    end
end
