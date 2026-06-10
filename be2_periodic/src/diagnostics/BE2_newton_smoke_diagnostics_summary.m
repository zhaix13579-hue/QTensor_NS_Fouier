function summary = BE2_newton_smoke_diagnostics_summary(solve_info, opts)
%BE2_NEWTON_SMOKE_DIAGNOSTICS_SUMMARY Extract high-level smoke diagnostics.
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_solve_info(solve_info);

    summary = struct();
    summary.initial_residual_norm = solve_info.initial_residual_norm;
    summary.final_residual_norm = solve_info.final_residual_norm;
    summary.residual_reduction_ratio = solve_info.residual_reduction_ratio;
    summary.iterations = solve_info.iterations;
    summary.converged = solve_info.converged;
    summary.reason = solve_info.reason;
    summary.residual_norms = solve_info.residual_norms;
    summary.alpha_history = solve_info.alpha_history;
    summary.gmres_flags = solve_info.gmres_flags;
    summary.gmres_relres = solve_info.gmres_relres;
    summary.gmres_iters = solve_info.gmres_iters;
    summary.q_min_lambda_history = solve_info.q_min_lambda_history;
    summary.q_max_lambda_history = solve_info.q_max_lambda_history;
    summary.q_min_distance_to_lower_history = solve_info.q_min_distance_to_lower_history;
    summary.q_min_distance_to_upper_history = solve_info.q_min_distance_to_upper_history;
    summary.q_num_violations_history = solve_info.q_num_violations_history;
    summary.used_analytic_jvp = solve_info.used_analytic_jvp;
    summary.monitor_summary = BE2_residual_monitor_summary(solve_info.monitor);
end

function validate_solve_info(solve_info)
    required = {'initial_residual_norm', 'final_residual_norm', ...
        'residual_reduction_ratio', 'iterations', 'converged', 'reason', ...
        'residual_norms', 'alpha_history', 'gmres_flags', 'gmres_relres', ...
        'gmres_iters', 'q_min_lambda_history', 'q_max_lambda_history', ...
        'q_min_distance_to_lower_history', 'q_min_distance_to_upper_history', ...
        'q_num_violations_history', 'used_analytic_jvp', 'monitor'};
    for k = 1:numel(required)
        if ~isfield(solve_info, required{k})
            error('BE2_newton_smoke_diagnostics_summary:MissingField', ...
                'solve_info missing field %s.', required{k});
        end
    end
end
