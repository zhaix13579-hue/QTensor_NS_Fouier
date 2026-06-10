function rdiag = BE2_reference_refinement_diagnostics(opts)
%BE2_REFERENCE_REFINEMENT_DIAGNOSTICS Compare extra-fine reference strengths.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    dt_list = get_option(opts, 'convergence_dt_list', [1.0e-5, 5.0e-6, 2.5e-6]);
    dt_list = dt_list(:).';
    ref_values = [min(dt_list) / 2, min(dt_list) / 4];
    reports = cell(2, 1);
    v_last = NaN(1, 2);
    q_last = NaN(1, 2);
    for k = 1:2
        run_opts = opts;
        run_opts.convergence_dt_list = dt_list;
        run_opts.convergence_dt_ref = ref_values(k);
        run_opts.convergence_max_steps = get_option(opts, 'convergence_max_steps', 40);
        reports{k} = BE2_temporal_convergence_smoke_experiment_v2(run_opts);
        v_last(k) = last_finite(reports{k}.orders.v_l2);
        q_last(k) = last_finite(reports{k}.orders.q_l2);
    end
    diff_v = abs(v_last(2) - v_last(1));
    rdiag = struct();
    rdiag.dt_ref_values = ref_values;
    rdiag.q_orders_last = q_last;
    rdiag.v_orders_last = v_last;
    rdiag.v_order_difference = diff_v;
    rdiag.reference_sensitivity_detected = diff_v > 0.2;
    rdiag.reports = reports;
    if rdiag.reference_sensitivity_detected
        rdiag.notes = 'velocity order changes with reference refinement; stronger reference may be needed';
    else
        rdiag.notes = 'velocity order is not strongly changed by this reference refinement check';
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
