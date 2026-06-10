function report = BE2_stronger_reference_velocity_experiment(opts)
%BE2_STRONGER_REFERENCE_VELOCITY_EXPERIMENT Smoke reference-strength check.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    cfg = config(opts);
    ref_list = [min(cfg.dt_list) / 2, min(cfg.dt_list) / 4, min(cfg.dt_list) / 8];
    reports = cell(numel(ref_list), 1);
    v_orders = NaN(numel(ref_list), numel(cfg.dt_list) - 1);
    q_orders = NaN(size(v_orders));
    v_last = NaN(numel(ref_list), 1);
    q_last = NaN(numel(ref_list), 1);
    v_plateau = false(numel(ref_list), 1);
    q_plateau = false(numel(ref_list), 1);

    for k = 1:numel(ref_list)
        run_opts = cfg.opts;
        run_opts.convergence_dt_list = cfg.dt_list;
        run_opts.convergence_T = cfg.T;
        run_opts.convergence_dt_ref = ref_list(k);
        run_opts.convergence_max_steps = cfg.max_steps;
        reports{k} = BE2_temporal_convergence_smoke_experiment_v2(run_opts);
        v_orders(k, :) = reports{k}.orders.v_l2;
        q_orders(k, :) = reports{k}.orders.q_l2;
        v_last(k) = last_finite(v_orders(k, :));
        q_last(k) = last_finite(q_orders(k, :));
        v_plateau(k) = max(reports{k}.errors.v_l2) < cfg.roundoff_floor;
        q_plateau(k) = max(reports{k}.errors.q_l2) < cfg.roundoff_floor;
    end

    report = struct();
    report.dt_list = cfg.dt_list;
    report.T = cfg.T;
    report.dt_ref_list = ref_list;
    report.v_orders_by_reference = v_orders;
    report.q_orders_by_reference = q_orders;
    report.v_order_last_by_reference = v_last.';
    report.q_order_last_by_reference = q_last.';
    report.v_order_variation = finite_range(v_last);
    report.q_order_variation = finite_range(q_last);
    report.v_machine_precision_plateau = all(v_plateau);
    report.q_machine_precision_plateau = all(q_plateau);
    report.reference_quality_conclusion = classify_reference(report);
    report.reports = reports;
end

function cfg = config(user_opts)
    cfg = struct();
    cfg.dt_list = get_option(user_opts, 'convergence_dt_list', [1.0e-5, 5.0e-6, 2.5e-6]);
    cfg.dt_list = cfg.dt_list(:).';
    cfg.T = get_option(user_opts, 'convergence_T', 1.0e-5);
    cfg.max_steps = get_option(user_opts, 'convergence_max_steps', 40);
    cfg.roundoff_floor = get_option(user_opts, 'convergence_roundoff_floor', 1.0e-13);
    cfg.opts = user_opts;
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function value = last_finite(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function value = finite_range(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = max(x) - min(x);
    end
end

function conclusion = classify_reference(report)
    if report.v_machine_precision_plateau || report.q_machine_precision_plateau
        conclusion = 'non_informative_machine_precision';
    elseif report.v_order_variation > 0.2
        conclusion = 'reference_still_too_weak';
    elseif report.v_order_variation < 0.1 && report.q_order_variation < 0.2
        conclusion = 'reference_sufficient_for_smoke';
    else
        conclusion = 'unresolved';
    end
end
