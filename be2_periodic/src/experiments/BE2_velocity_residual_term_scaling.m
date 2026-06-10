function scal = BE2_velocity_residual_term_scaling(report_or_runs, ops, params, opts)
%BE2_VELOCITY_RESIDUAL_TERM_SCALING Inspect velocity residual term magnitudes.
    if nargin < 1
        report_or_runs = [];
    end
    if nargin < 2
        ops = struct(); %#ok<NASGU>
    end
    if nargin < 3
        params = struct(); %#ok<NASGU>
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    report = ensure_report_with_terms(report_or_runs, opts);
    dt_list = report.dt_list(:).';
    n = numel(dt_list);
    fields = term_fields();
    term_norms = struct();
    term_ratios = struct();
    for f = 1:numel(fields)
        values = NaN(1, n);
        for k = 1:n
            values(k) = final_history_value(report.run_outputs{k}.history, fields{f});
        end
        term_norms.(fields{f}) = values;
        term_ratios.(fields{f}) = adjacent_ratios(values);
    end

    last_values = zeros(1, numel(fields));
    for f = 1:numel(fields)
        last_values(f) = last_finite(term_norms.(fields{f}));
    end
    [~, idx] = max(last_values);

    scal = struct();
    scal.dt_list = dt_list;
    scal.term_norms = term_norms;
    scal.term_ratios = term_ratios;
    for f = 1:numel(fields)
        scal.(fields{f}) = term_norms.(fields{f});
        scal.([fields{f} '_ratio']) = term_ratios.(fields{f});
    end
    scal.dominant_term = fields{idx};
    scal.pressure_to_rho_ratio = safe_ratio(term_norms.pressure_grad_norm, ...
        term_norms.rho_v_term_norm);
    scal.projection_to_velocity_ratio = safe_ratio(term_norms.projection_correction_norm, ...
        term_norms.rho_v_term_norm);
    scal.has_naninf = any_nonfinite(term_norms);
    scal.term_scaling_conclusion = classify_terms(scal);
end

function fields = term_fields()
    fields = {'rho_v_term_norm', 'adv_v_term_norm', 'divN_Iplus_norm', ...
        'viscous_term_norm', 'divKM4_term_norm', 'gradQ_Iplus_norm', ...
        'pressure_grad_norm', 'projection_correction_norm', ...
        'velocity_residual_norm'};
end

function report = ensure_report_with_terms(input, opts)
    if isstruct(input) && isfield(input, 'run_outputs') && has_term_history(input)
        report = input;
        return;
    end
    run_opts = opts;
    run_opts.collect_velocity_term_history = true;
    if ~isfield(run_opts, 'convergence_T')
        run_opts.convergence_T = 2.0e-5;
    end
    if ~isfield(run_opts, 'convergence_max_steps')
        run_opts.convergence_max_steps = 40;
    end
    report = BE2_temporal_convergence_smoke_experiment_v2(run_opts);
end

function tf = has_term_history(report)
    tf = false;
    if isempty(report.run_outputs)
        return;
    end
    h = report.run_outputs{1}.history;
    tf = isfield(h, 'rho_v_term_norm') && any(isfinite(h.rho_v_term_norm));
end

function value = final_history_value(history, name)
    value = NaN;
    if isfield(history, name)
        x = history.(name);
        idx = find(isfinite(x), 1, 'last');
        if ~isempty(idx)
            value = x(idx);
        end
    end
end

function ratios = adjacent_ratios(values)
    ratios = NaN(1, max(0, numel(values) - 1));
    for k = 1:numel(ratios)
        ratios(k) = values(k) / max(realmin, values(k + 1));
    end
end

function value = last_finite(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function ratio = safe_ratio(a, b)
    ratio = a ./ max(realmin, b);
end

function tf = any_nonfinite(s)
    tf = false;
    names = fieldnames(s);
    for k = 1:numel(names)
        tf = tf || any(~isfinite(s.(names{k})));
    end
end

function text = classify_terms(scal)
    pressure_last = last_finite(scal.pressure_grad_norm);
    rho_last = last_finite(scal.rho_v_term_norm);
    proj_last = last_finite(scal.projection_correction_norm);
    if scal.has_naninf
        text = 'term_scaling_contains_nonfinite_values';
    elseif pressure_last > 5 * max(realmin, rho_last) || ...
            proj_last > 5 * max(realmin, rho_last)
        text = 'pressure_or_projection_terms_dominate_velocity_scale';
    else
        text = 'no_single_pressure_projection_dominance_detected';
    end
end
