function summary = BE2_step_summary_fixture(state_new, step_info, ops, params, opts)
%BE2_STEP_SUMMARY_FIXTURE Stable high-level smoke-step diagnostics.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_state(state_new, ops);

    div_before = get_scalar(step_info, 'div_before_projection', ...
        divergence_norm(state_new.v_tilde_new, ops));
    div_after = get_scalar(step_info, 'div_after_projection', ...
        divergence_norm(state_new.v_cur, ops));
    pressure_mean = mean(state_new.p_cur(:));

    solve_info = get_solve_info(step_info);
    initial_res = get_scalar(step_info, 'initial_residual_norm', ...
        get_scalar(solve_info, 'initial_residual_norm', NaN));
    final_res = get_scalar(step_info, 'final_residual_norm', ...
        get_scalar(solve_info, 'final_residual_norm', NaN));
    q_margin = BE2_q_margin_diagnostics(state_new.q_cur, opts);

    summary = struct();
    summary.initial_residual_norm = initial_res;
    summary.final_residual_norm = final_res;
    summary.residual_reduction_ratio = final_res / max(initial_res, eps);
    summary.iterations = get_scalar(solve_info, 'iterations', NaN);
    summary.accepted_alpha_history = get_vector(solve_info, 'alpha_history');
    summary.gmres_relres = get_vector(solve_info, 'gmres_relres');
    summary.used_analytic_jvp = logical(get_scalar(step_info, 'used_analytic_jvp', ...
        get_scalar(solve_info, 'used_analytic_jvp', false)));
    summary.div_before_projection = div_before;
    summary.div_after_projection = div_after;
    summary.div_reduction_ratio = div_after / max(1, div_before);
    summary.pressure_mean = pressure_mean;
    summary.q_min_lambda = q_margin.min_lambda;
    summary.q_max_lambda = q_margin.max_lambda;
    summary.q_distance_to_lower = q_margin.min_distance_to_lower;
    summary.q_distance_to_upper = q_margin.min_distance_to_upper;
    summary.q_admissible = q_margin.is_admissible;
    summary.q_close_to_boundary = q_margin.is_close_to_boundary;
    summary.state_shift_ok = state_shapes_ok(state_new, ops);
    summary.step_accepted = logical(get_scalar(step_info, 'step_accepted', ...
        default_step_accepted(summary)));
    summary.reason = get_reason(step_info, solve_info);
end

function solve_info = get_solve_info(step_info)
    if isstruct(step_info) && isfield(step_info, 'solve_info') && isstruct(step_info.solve_info)
        solve_info = step_info.solve_info;
    else
        solve_info = struct();
    end
end

function n = divergence_norm(v, ops)
    divv = BE2_periodic_divergence(v, ops);
    n = norm(divv(:), 2);
end

function value = get_scalar(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        raw = s.(name);
        if islogical(raw)
            value = double(raw);
        elseif isnumeric(raw)
            value = double(raw(1));
        end
    end
end

function value = get_vector(s, name)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name)(:);
    else
        value = [];
    end
end

function reason = get_reason(step_info, solve_info)
    reason = '';
    if isstruct(step_info) && isfield(step_info, 'reason') && ~isempty(step_info.reason)
        reason = char(step_info.reason);
    elseif isstruct(solve_info) && isfield(solve_info, 'reason') && ~isempty(solve_info.reason)
        reason = char(solve_info.reason);
    end
end

function tf = default_step_accepted(summary)
    tf = isfinite(summary.initial_residual_norm) && ...
        isfinite(summary.final_residual_norm) && ...
        summary.final_residual_norm < summary.initial_residual_norm && ...
        summary.q_admissible && isfinite(summary.div_after_projection) && ...
        abs(summary.pressure_mean) < inf;
end

function tf = state_shapes_ok(state_new, ops)
    tf = isequal(size(state_new.q_prev), [ops.Ny, ops.Nx, 5]) && ...
        isequal(size(state_new.q_cur), [ops.Ny, ops.Nx, 5]) && ...
        isequal(size(state_new.v_prev), [ops.Ny, ops.Nx, 3]) && ...
        isequal(size(state_new.v_cur), [ops.Ny, ops.Nx, 3]) && ...
        isequal(size(state_new.v_tilde_new), [ops.Ny, ops.Nx, 3]) && ...
        isequal(size(state_new.p_cur), [ops.Ny, ops.Nx]);
end

function validate_state(state_new, ops)
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 'v_tilde_new'};
    for k = 1:numel(required)
        if ~isstruct(state_new) || ~isfield(state_new, required{k})
            error('BE2_step_summary_fixture:MissingStateField', ...
                'state_new missing field %s.', required{k});
        end
    end
    if ~state_shapes_ok(state_new, ops)
        error('BE2_step_summary_fixture:InvalidStateShape', ...
            'state_new fields do not match BE2 shape conventions.');
    end
end
