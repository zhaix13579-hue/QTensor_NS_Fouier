function diag = test_BE2_periodic_progress_logger()
%TEST_BE2_PERIODIC_PROGRESS_LOGGER Round 41 progress logger contract.
    logger = BE2_periodic_progress_logger(struct('progress_enabled', true, ...
        'progress_stride', 3, 'runtime_cap_seconds', 0));
    required = {'progress_enabled', 'progress_stride', ...
        'runtime_cap_seconds', 'record_fields', 'records', ...
        'runtime_cap_reached', 'changes_solver_state', ...
        'pressure_diagnostic_only'};
    require_fields(logger, required);
    expected = {'step', 'time', 'runtime_elapsed', 'q_margin_min', ...
        'div_after_projection', 'newton_iterations', 'gmres_iterations', ...
        'closure_max_iter', 'closure_max_grad_norm', ...
        'residual_reduction_ratio'};
    for k = 1:numel(expected)
        if ~any(strcmp(logger.record_fields, expected{k}))
            error('test_BE2_periodic_progress_logger:MissingField', ...
                'missing progress field %s.', expected{k});
        end
    end
    if logger.progress_stride ~= 3 || ~logger.runtime_cap_reached || ...
            logger.changes_solver_state || ~logger.pressure_diagnostic_only
        error('test_BE2_periodic_progress_logger:BadPolicy', ...
            'logger policy fields are incorrect.');
    end

    diag = struct();
    diag.progress_enabled = logger.progress_enabled;
    diag.progress_stride = logger.progress_stride;
    diag.runtime_cap_reached = logger.runtime_cap_reached;
    diag.record_field_count = numel(logger.record_fields);
    diag.changes_solver_state = logger.changes_solver_state;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_periodic_progress_logger:MissingStructField', ...
                'missing %s.', names{k});
        end
    end
end
