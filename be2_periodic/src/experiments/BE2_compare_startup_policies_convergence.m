function cmp = BE2_compare_startup_policies_convergence(opts)
%BE2_COMPARE_STARTUP_POLICIES_CONVERGENCE Compare convergence startup policies.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    policies = get_option(opts, 'startup_policy_list', ...
        {'legacy_smoke_startup', 'first_order_startup', 'fft_first_order_startup'});
    policies = cellstr(policies);

    reports = cell(numel(policies), 1);
    q_orders = [];
    v_orders = [];
    vtilde_orders = [];
    vprojected_orders = [];
    combined_qv_orders = [];
    div_after = NaN(numel(policies), 1);
    q_margin = NaN(numel(policies), 1);
    startup_residuals = NaN(numel(policies), 1);
    success = false(numel(policies), 1);

    for k = 1:numel(policies)
        run_opts = opts;
        run_opts.startup_policy = policies{k};
        reports{k} = BE2_temporal_convergence_velocity_diagnostics(run_opts);
        base = reports{k}.base_report;
        q_orders = assign_row(q_orders, k, base.orders.q_l2);
        v_orders = assign_row(v_orders, k, base.orders.v_l2);
        vtilde_orders = assign_row(vtilde_orders, k, reports{k}.vtilde_orders);
        vprojected_orders = assign_row(vprojected_orders, k, reports{k}.vprojected_orders);
        combined_qv_orders = assign_row(combined_qv_orders, k, base.orders.combined_qv_l2);
        div_after(k) = reports{k}.max_div_after_projection;
        q_margin(k) = reports{k}.q_margin_min;
        startup_residuals(k) = max_startup_residual(base.startup_info);
        success(k) = base.all_success;
    end

    cmp = struct();
    cmp.policies = policies;
    cmp.reports = reports;
    cmp.q_orders = q_orders;
    cmp.v_orders = v_orders;
    cmp.vtilde_orders = vtilde_orders;
    cmp.vprojected_orders = vprojected_orders;
    cmp.combined_qv_orders = combined_qv_orders;
    cmp.div_after_projection = div_after;
    cmp.q_margin = q_margin;
    cmp.startup_residuals = startup_residuals;
    cmp.success = success;
    cmp.v_last_orders = row_last_finite(v_orders);
    cmp.q_last_orders = row_last_finite(q_orders);
    cmp.startup_policy_conclusion = classify(cmp);
end

function A = assign_row(A, row, values)
    values = values(:).';
    if isempty(A)
        A = NaN(row, numel(values));
    elseif size(A, 2) < numel(values)
        A(:, end + 1:numel(values)) = NaN;
    elseif size(A, 1) < row
        A(row, :) = NaN;
    end
    A(row, 1:numel(values)) = values;
end

function vals = row_last_finite(A)
    vals = NaN(size(A, 1), 1);
    for k = 1:size(A, 1)
        idx = find(isfinite(A(k, :)), 1, 'last');
        if ~isempty(idx)
            vals(k) = A(k, idx);
        end
    end
end

function value = max_startup_residual(startup_infos)
    value = NaN;
    vals = NaN(numel(startup_infos), 1);
    for k = 1:numel(startup_infos)
        if isfield(startup_infos{k}, 'final_residual_norm')
            vals(k) = startup_infos{k}.final_residual_norm;
        end
    end
    if any(isfinite(vals))
        value = max(vals(isfinite(vals)));
    end
end

function conclusion = classify(cmp)
    fft_idx = find(strcmp(cmp.policies, 'fft_first_order_startup'), 1);
    legacy_idx = find(strcmp(cmp.policies, 'legacy_smoke_startup'), 1);
    first_idx = find(strcmp(cmp.policies, 'first_order_startup'), 1);
    if isempty(fft_idx) || ~cmp.success(fft_idx) || cmp.q_margin(fft_idx) < 0.25 || ...
            cmp.div_after_projection(fft_idx) > 1.0e-6
        conclusion = 'fft_startup_problem_detected';
        return;
    end
    fft_v = cmp.v_last_orders(fft_idx);
    other_idx = setdiff(1:numel(cmp.policies), fft_idx);
    other_v = cmp.v_last_orders(other_idx);
    if isfinite(fft_v) && any(isfinite(other_v)) && fft_v > max(other_v) + 0.2
        conclusion = 'fft_startup_improves_velocity_order';
    elseif ~isempty(legacy_idx) && isfinite(cmp.v_last_orders(legacy_idx)) && ...
            isfinite(fft_v) && cmp.v_last_orders(legacy_idx) + 0.2 < fft_v
        conclusion = 'legacy_startup_worse';
    elseif ~isempty(first_idx) && isfinite(cmp.v_last_orders(first_idx)) && ...
            isfinite(fft_v) && abs(cmp.v_last_orders(first_idx) - fft_v) < 0.1
        conclusion = 'startup_policy_not_dominant';
    elseif isfinite(fft_v)
        conclusion = 'unresolved';
    else
        conclusion = 'unresolved';
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
