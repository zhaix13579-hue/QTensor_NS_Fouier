function diag = BE2_collect_step_diagnostics(state, step_info, opts)
%BE2_COLLECT_STEP_DIAGNOSTICS Compact per-step diagnostics for solver runs.
    if nargin < 3 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    diag = struct();
    diag.time = get_field(state, 't_cur', NaN);
    diag.step = get_field(state, 'step', NaN);
    diag.success = logical(get_field(step_info, 'success', false));
    diag.reason = string(get_field(step_info, 'reason', 'unknown'));
    diag.newton_iterations = get_field(step_info, 'newton_iterations', NaN);
    diag.gmres_iterations = get_field(step_info, 'gmres_iterations', NaN);
    diag.initial_residual_norm = get_field(step_info, 'initial_residual_norm', NaN);
    diag.final_residual_norm = get_field(step_info, 'final_residual_norm', NaN);
    diag.residual_reduction_ratio = get_field(step_info, 'residual_reduction_ratio', NaN);
    diag.q_margin_min = get_field(step_info, 'q_margin_min', NaN);
    diag.qbar_projection_count = get_field(step_info, 'qbar_projection_count', NaN);
    diag.div_after_projection = get_field(step_info, 'div_after_projection', NaN);
    diag.pressure_mean = get_field(step_info, 'pressure_mean', NaN);
    closure = get_field(step_info, 'closure', struct());
    diag.closure_max_iter = get_field(closure, 'max_closure_iter', NaN);
    diag.closure_max_grad_norm = get_field(closure, 'max_closure_grad_norm', NaN);
    diag.closure_reset_count = get_field(closure, 'closure_reset_count', NaN);
    diag.closure_failure_count = get_field(closure, 'closure_failure_count', NaN);
    diag.closure_line_search_failure_count = get_field(closure, ...
        'closure_line_search_failure_count', NaN);
    diag.runtime = get_field(step_info, 'runtime', NaN);
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
