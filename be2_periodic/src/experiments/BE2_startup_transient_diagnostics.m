function sdiag = BE2_startup_transient_diagnostics(opts)
%BE2_STARTUP_TRANSIENT_DIAGNOSTICS Compare short windows for velocity order.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    T_list = get_option(opts, 'startup_T_list', [2.0e-5, 4.0e-5]);
    T_list = T_list(:).';
    reports = cell(numel(T_list), 1);
    q_last = NaN(size(T_list));
    v_last = NaN(size(T_list));
    qv_last = NaN(size(T_list));
    for k = 1:numel(T_list)
        run_opts = opts;
        run_opts.convergence_T = T_list(k);
        run_opts.convergence_max_steps = get_option(opts, 'convergence_max_steps', 40);
        reports{k} = BE2_temporal_convergence_smoke_experiment_v2(run_opts);
        q_last(k) = last_finite(reports{k}.orders.q_l2);
        v_last(k) = last_finite(reports{k}.orders.v_l2);
        qv_last(k) = last_finite(reports{k}.orders.combined_qv_l2);
    end
    improvement = v_last(end) - v_last(1);
    sdiag = struct();
    sdiag.T_list = T_list;
    sdiag.q_orders_last = q_last;
    sdiag.v_orders_last = v_last;
    sdiag.combined_qv_orders_last = qv_last;
    sdiag.v_order_improvement = improvement;
    sdiag.startup_transient_suspected = improvement > 0.2;
    sdiag.reports = reports;
    if sdiag.startup_transient_suspected
        sdiag.notes = 'velocity order improves in the longer short window; startup transient is plausible';
    else
        sdiag.notes = 'velocity order does not clearly improve with the longer short window';
    end
end

function value = get_option(opts, name, fallback)
    value = fallback;
    if isstruct(opts) && isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    end
end

function value = last_finite(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end
