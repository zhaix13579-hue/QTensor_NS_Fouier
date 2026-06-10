function report = BE2_temporal_convergence_velocity_diagnostics(opts)
%BE2_TEMPORAL_CONVERGENCE_VELOCITY_DIAGNOSTICS Velocity-order smoke report.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    base = BE2_temporal_convergence_smoke_experiment_v2(opts);
    ops = BE2_periodic_operators(base.Nx, base.Ny, 2*pi, 2*pi);
    ncmp = numel(base.dt_list);
    ref_state = base.final_states{end};
    vdiag = repmat(empty_vdiag(), ncmp, 1);
    v_component_errors = NaN(3, ncmp);
    for k = 1:ncmp
        params = make_params(base.dt_list(k));
        vdiag(k) = BE2_velocity_error_diagnostics(base.final_states{k}, ...
            ref_state, ops, params, opts);
        v_component_errors(:, k) = vdiag(k).v_component_errors_l2(:);
    end

    cmp_opts = opts;
    cmp_opts.dt_list = base.dt_list;
    vcmp = BE2_compare_vtilde_vprojected_errors(base.final_states(1:ncmp), ...
        ref_state, ops, make_params(base.dt_list(1)), cmp_opts);
    conclusion = classify_velocity_order(base, vcmp);

    report = struct();
    report.dt_list = base.dt_list;
    report.dt_ref = base.dt_ref;
    report.T = base.T;
    report.startup_policy = base.startup_policy;
    report.v_errors = base.errors.v_l2;
    report.v_component_errors = v_component_errors;
    report.vtilde_errors = vcmp.vtilde_l2;
    report.vprojected_errors = vcmp.vprojected_l2;
    report.projection_correction_errors = vcmp.projection_correction_l2;
    report.v_orders = base.orders.v_l2;
    report.vtilde_orders = vcmp.vtilde_order;
    report.vprojected_orders = vcmp.vprojected_order;
    report.projection_correction_orders = vcmp.projection_correction_order;
    report.velocity_component_dominance = {vdiag.v_component_dominance};
    report.div_vprojected_l2 = vcmp.div_vprojected_l2;
    report.div_vtilde_l2 = vcmp.div_vtilde_l2;
    report.startup_transient_notes = startup_note(base);
    report.reference_quality_notes = reference_note(base);
    report.velocity_order_conclusion = conclusion;
    report.startup_parameter_warning = base.startup_parameter_warning;
    report.base_report = base;
    report.velocity_diagnostics = vdiag;
    report.vtilde_vprojected_comparison = vcmp;
    report.q_margin_min = min_cell_field(base.run_info, 'min_q_distance_to_lower');
    report.max_div_after_projection = max(vcmp.div_vprojected_l2);
end

function proto = empty_vdiag()
    proto = struct('v_l2', NaN, 'v_linf', NaN, 'v1_l2', NaN, ...
        'v2_l2', NaN, 'v3_l2', NaN, 'div_v_l2', NaN, ...
        'div_v_linf', NaN, 'div_error_l2', NaN, ...
        'curl_or_vorticity_l2', NaN, 'grad_v_l2', NaN, ...
        'v_mean_error', NaN(1, 3), 'v_mean_error_l2', NaN, ...
        'v_component_errors_l2', NaN(1, 3), 'v_component_dominance', '');
end

function params = make_params(dt)
    params = BE2_default_params(struct('dt', dt, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
end

function conclusion = classify_velocity_order(base, vcmp)
    last_v = last_finite(base.orders.v_l2);
    last_vtilde = last_finite(vcmp.vtilde_order);
    last_vproj = last_finite(vcmp.vprojected_order);
    if max(base.errors.v_l2) < 1.0e-13
        conclusion = 'non_informative_machine_precision';
    elseif isfinite(last_v) && last_v >= 1.8
        conclusion = 'velocity_appears_second_order';
    elseif strcmp(base.reference_quality, 'weak')
        conclusion = 'velocity_below_second_order_reference_not_strong_enough';
    elseif isfinite(last_vtilde) && isfinite(last_vproj) && ...
            last_vtilde >= 1.8 && last_vproj < 1.8
        conclusion = 'velocity_below_second_order_projection_effect_suspected';
    else
        conclusion = 'velocity_below_second_order_unresolved';
    end
end

function value = last_finite(x)
    value = NaN;
    x = x(:).';
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function text = startup_note(base)
    text = ['startup transient is not isolated by the base velocity diagnostic; ', ...
        'use BE2_startup_transient_diagnostics for the T-window comparison'];
end

function text = reference_note(base)
    if strcmp(base.reference_quality, 'stronger_smoke_reference')
        text = 'extra-fine smoke reference is used; reference refinement diagnostic should confirm sensitivity';
    else
        text = 'reference quality is weak';
    end
end

function value = min_cell_field(c, name)
    vals = NaN(numel(c), 1);
    for k = 1:numel(c)
        vals(k) = c{k}.(name);
    end
    value = min(vals);
end
