function logger = BE2_periodic_progress_logger(opts)
%BE2_PERIODIC_PROGRESS_LOGGER Round 41 progress logging configuration.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    logger = struct();
    logger.progress_enabled = logical(get_value(opts, 'progress_enabled', true));
    logger.progress_stride = max(1, round(get_value(opts, ...
        'progress_stride', 5)));
    logger.runtime_cap_seconds = get_value(opts, 'runtime_cap_seconds', Inf);
    logger.record_fields = {'step', 'time', 'runtime_elapsed', ...
        'q_margin_min', 'div_after_projection', 'newton_iterations', ...
        'gmres_iterations', 'closure_max_iter', 'closure_max_grad_norm', ...
        'residual_reduction_ratio'};
    logger.records = repmat(empty_record(), 0, 1);
    logger.runtime_cap_reached = logger.runtime_cap_seconds <= 0;
    logger.changes_solver_state = false;
    logger.pressure_diagnostic_only = true;
end

function rec = empty_record()
    rec = struct('step', NaN, 'time', NaN, 'runtime_elapsed', NaN, ...
        'q_margin_min', NaN, 'div_after_projection', NaN, ...
        'newton_iterations', NaN, 'gmres_iterations', NaN, ...
        'closure_max_iter', NaN, 'closure_max_grad_norm', NaN, ...
        'residual_reduction_ratio', NaN);
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
