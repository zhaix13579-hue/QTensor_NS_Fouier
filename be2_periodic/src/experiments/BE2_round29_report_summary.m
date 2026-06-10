function summary = BE2_round29_report_summary(fft_report, cmp, scaling_report)
%BE2_ROUND29_REPORT_SUMMARY Stable high-level Round 29 summary.
    summary = struct();
    summary.fft_startup_policy = get_field(fft_report, 'startup_policy', '');
    summary.fft_v_orders = get_field(fft_report, 'v_orders', []);
    summary.fft_q_orders = get_field(fft_report, 'q_orders', []);
    summary.fft_velocity_order_conclusion = get_field(fft_report, ...
        'velocity_order_conclusion', '');
    summary.policy_comparison_conclusion = get_field(cmp, ...
        'startup_policy_conclusion', '');
    summary.policy_names = get_field(cmp, 'policies', {});
    summary.policy_v_last_orders = get_field(cmp, 'v_last_orders', []);
    summary.exact_state_R_orders = get_nested(scaling_report, {'orders', 'R_norm'}, []);
    summary.exact_state_scaling_conclusion = get_field(scaling_report, ...
        'scaling_conclusion', '');
end

function value = get_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name)
        value = s.(name);
    end
end

function value = get_nested(s, names, fallback)
    value = fallback;
    cur = s;
    for k = 1:numel(names)
        if ~isstruct(cur) || ~isfield(cur, names{k})
            return;
        end
        cur = cur.(names{k});
    end
    value = cur;
end
