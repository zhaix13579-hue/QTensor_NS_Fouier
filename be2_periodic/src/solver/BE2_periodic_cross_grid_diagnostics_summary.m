function trend = BE2_periodic_cross_grid_diagnostics_summary(results, opts)
%BE2_PERIODIC_CROSS_GRID_DIAGNOSTICS_SUMMARY Summarize bounded grid trends.
    if nargin < 1 || isempty(results)
        results = {};
    end
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    rows = normalize_results(results);
    trend = struct();
    trend.case_table = rows;
    trend.grid_levels = [rows.Nx];
    trend.steps_completed = [rows.num_steps_completed];
    trend.runtime_total = [rows.runtime_total];
    trend.runtime_per_step = [rows.runtime_per_step];
    trend.max_div_after_projection = [rows.max_div_after_projection];
    trend.min_q_margin = [rows.min_q_margin];
    trend.max_closure_iter = [rows.max_closure_iter];
    trend.max_closure_grad_norm = [rows.max_closure_grad_norm];
    trend.max_newton_iterations = [rows.max_newton_iterations];
    trend.max_gmres_iterations = [rows.max_gmres_iterations];
    trend.closure_failure_count = [rows.closure_failure_count];
    trend.newton_failure_count = [rows.newton_failure_count];
    trend.threshold_pass = [rows.threshold_pass];
    trend.conclusion = choose_conclusion(rows);
    trend.pressure_diagnostic_only = true;
    trend.production_validated = false;
    trend.not_spatial_convergence_experiment = true;
end

function rows = normalize_results(results)
    if isstruct(results)
        rows = repmat(empty_row(), numel(results), 1);
        for k = 1:numel(results)
            rows(k) = row_from_result(results(k));
        end
    elseif iscell(results)
        rows = repmat(empty_row(), numel(results), 1);
        for k = 1:numel(results)
            rows(k) = row_from_result(results{k});
        end
    else
        rows = repmat(empty_row(), 0, 1);
    end
    rows = rows(:);
end

function row = row_from_result(s)
    row = empty_row();
    if ~isstruct(s)
        return;
    end
    row.case_name = string(get_field(s, 'case_name', ""));
    row.Nx = get_field(s, 'Nx', NaN);
    row.Ny = get_field(s, 'Ny', NaN);
    row.num_steps_requested = get_field(s, 'num_steps_requested', NaN);
    row.num_steps_completed = get_field(s, 'num_steps_completed', NaN);
    row.success = logical(get_field(s, 'success', false));
    row.reason = string(get_field(s, 'reason', ""));
    row.conclusion = string(get_field(s, 'conclusion', ""));
    row.runtime_total = get_field(s, 'runtime_total', NaN);
    row.runtime_per_step = get_field(s, 'runtime_per_step', ...
        runtime_per_step(row.runtime_total, row.num_steps_completed));
    row.max_div_after_projection = get_field(s, ...
        'max_div_after_projection', NaN);
    row.min_q_margin = get_field(s, 'min_q_margin', NaN);
    row.max_closure_iter = get_field(s, 'max_closure_iter', NaN);
    row.max_closure_grad_norm = get_field(s, ...
        'max_closure_grad_norm', NaN);
    row.closure_failure_count = get_field(s, 'closure_failure_count', NaN);
    row.newton_failure_count = get_field(s, 'newton_failure_count', NaN);
    row.max_newton_iterations = get_field(s, ...
        'max_newton_iterations', NaN);
    row.max_gmres_iterations = get_field(s, 'max_gmres_iterations', NaN);
    row.threshold_pass = threshold_pass_from_result(s);
end

function row = empty_row()
    row = struct('case_name', "", 'Nx', NaN, 'Ny', NaN, ...
        'num_steps_requested', NaN, 'num_steps_completed', NaN, ...
        'success', false, 'reason', "", 'conclusion', "", ...
        'runtime_total', NaN, 'runtime_per_step', NaN, ...
        'max_div_after_projection', NaN, 'min_q_margin', NaN, ...
        'max_closure_iter', NaN, 'max_closure_grad_norm', NaN, ...
        'closure_failure_count', NaN, 'newton_failure_count', NaN, ...
        'max_newton_iterations', NaN, 'max_gmres_iterations', NaN, ...
        'threshold_pass', false);
end

function conclusion = choose_conclusion(rows)
    if isempty(rows)
        conclusion = "unresolved";
        return;
    end
    text = lower(join(string({rows.reason}) + " " + ...
        string({rows.conclusion}), " "));
    if contains(text, "runtime_cap_reached")
        conclusion = "n16_or_n32_runtime_cap_reached";
    elseif any(~[rows.success]) || any([rows.closure_failure_count] > 0) || ...
            any([rows.newton_failure_count] > 0)
        conclusion = "grid_level_failure_detected";
    elseif any(~[rows.threshold_pass])
        conclusion = "diagnostics_degrade_with_grid";
    elseif diagnostics_degrade(rows)
        conclusion = "diagnostics_degrade_with_grid";
    else
        conclusion = "cross_grid_diagnostics_stable_in_bounded_runs";
    end
end

function tf = diagnostics_degrade(rows)
    divs = [rows.max_div_after_projection];
    margins = [rows.min_q_margin];
    finite_div = divs(isfinite(divs));
    finite_margin = margins(isfinite(margins));
    tf = false;
    if ~isempty(finite_div) && max(finite_div) > 1.0e-6
        tf = true;
    end
    if ~isempty(finite_margin) && min(finite_margin) <= 0
        tf = true;
    end
end

function tf = threshold_pass_from_result(s)
    if isfield(s, 'threshold_pass') && ~isempty(s.threshold_pass)
        tf = logical(s.threshold_pass);
        return;
    end
    check = get_field(s, 'threshold_check', struct());
    tf = isstruct(check) && isfield(check, 'pass') && logical(check.pass);
end

function value = runtime_per_step(total, steps)
    if isfinite(total) && isfinite(steps) && steps > 0
        value = total ./ steps;
    else
        value = NaN;
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
