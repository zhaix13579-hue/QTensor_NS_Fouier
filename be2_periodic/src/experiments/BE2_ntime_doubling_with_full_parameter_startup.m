function report = BE2_ntime_doubling_with_full_parameter_startup(opts)
%BE2_NTIME_DOUBLING_WITH_FULL_PARAMETER_STARTUP Smoke Cauchy with new startup.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    run_opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'closure_diagnostics', true, ...
        'gmres_tol', 1.0e-7, 'gmres_maxit', 30, ...
        'newton_smoke_max_iter', 6, 'newton_smoke_res_tol', 1.0e-10, ...
        'q_boundary_warning_margin', 1.0e-3, ...
        'startup_policy', 'full_parameter_first_order_startup', ...
        'primary_metrics', ["q_l2", "v_l2", "vtilde_l2", "combined_qv_l2"], ...
        'run_spatial_check', false, ...
        'ntime_Nx', 4, 'ntime_Ny', 4, 'ntime_T', 4.0e-5, ...
        'ntime_list', [2, 4, 8, 16], 'ntime_max_steps', 16));
    run_opts = override_options(run_opts, opts);
    run_opts.startup_policy = 'full_parameter_first_order_startup';
    run_opts.primary_metrics = ["q_l2", "v_l2", "vtilde_l2", "combined_qv_l2"];

    base = BE2_ntime_doubling_self_convergence_experiment(run_opts);
    report = base;
    report.experiment_name = 'ntime_doubling_with_full_parameter_startup';
    report.startup_policy = 'full_parameter_first_order_startup';
    report.pressure_diagnostics = struct();
    report.pressure_diagnostics.p_zero_mean_l2 = get_diff_field(base.diffs, 'p_zero_mean_l2');
    report.pressure_diagnostics.gradp_l2 = get_diff_field(base.diffs, 'gradp_l2');
    report.round33_base_conclusion = base.conclusion;
    report.conclusion = choose_round33_conclusion(base);
    report.notes = make_notes(report);
end

function conclusion = choose_round33_conclusion(base)
    q_order = last_finite(base.orders.q_l2);
    v_order = last_finite(base.orders.v_l2);
    qv_order = last_finite(base.orders.combined_qv_l2);
    if strcmp(base.conclusion, 'qv_appears_second_order_in_self_convergence') || ...
            (all(isfinite([q_order, v_order, qv_order])) && ...
            min([q_order, v_order, qv_order]) > 1.7)
        conclusion = 'qv_L2_self_convergence_improved_with_full_parameter_startup';
    elseif all(isfinite([q_order, v_order, qv_order])) && ...
            max([q_order, v_order, qv_order]) < 1.5
        conclusion = 'qv_L2_still_first_order_startup_not_only_issue';
    elseif ~all(base.solver_success) || ~isempty(base.orders.warnings)
        conclusion = 'non_informative_short_time_transient';
    else
        conclusion = 'unresolved';
    end
end

function text = make_notes(report)
    switch report.conclusion
        case 'qv_L2_self_convergence_improved_with_full_parameter_startup'
            text = 'reference-free q/v L2 Cauchy orders improved with full-parameter startup';
        case 'qv_L2_still_first_order_startup_not_only_issue'
            text = 'q/v L2 Cauchy orders remain first order with full-parameter startup';
        case 'non_informative_short_time_transient'
            text = 'full-parameter startup Cauchy smoke is not informative; inspect warnings and solver flags';
        otherwise
            text = ['full-parameter startup Cauchy smoke completed; conclusion = ', ...
                report.conclusion];
    end
end

function value = get_diff_field(diffs, name)
    value = NaN;
    if isstruct(diffs) && isfield(diffs, name)
        value = diffs.(name);
    end
end

function value = last_finite(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function out = override_options(out, user_opts)
    names = fieldnames(user_opts);
    for k = 1:numel(names)
        out.(names{k}) = user_opts.(names{k});
    end
    out = BE2_default_options(out);
end
