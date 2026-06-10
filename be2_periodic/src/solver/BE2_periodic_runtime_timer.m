function timer = BE2_periodic_runtime_timer(varargin)
%BE2_PERIODIC_RUNTIME_TIMER Passive runtime stage accumulator.
%   timer = BE2_periodic_runtime_timer(opts) creates a timer.  Subsequent
%   calls use timer = BE2_periodic_runtime_timer(timer, action, stage).
    if nargin == 0 || ~is_timer(varargin{1})
        if nargin == 0
            opts = struct();
        else
            opts = varargin{1};
        end
        timer = new_timer(opts);
        return;
    end

    timer = varargin{1};
    if nargin < 2
        return;
    end
    action = string(varargin{2});
    if nargin >= 3
        stage = char(varargin{3});
    else
        stage = '';
    end

    switch action
        case "start"
            timer = start_stage(timer, stage);
        case "stop"
            timer = stop_stage(timer, stage);
        case "add"
            value = 0;
            if nargin >= 4
                value = varargin{4};
            end
            timer = add_stage(timer, stage, value);
        case "finalize"
            timer = finalize_timer(timer);
        otherwise
            error('BE2_periodic_runtime_timer:BadAction', ...
                'unknown timer action %s.', action);
    end
end

function timer = new_timer(opts)
    stages = stage_names();
    elapsed = struct();
    active = struct();
    counts = struct();
    for k = 1:numel(stages)
        elapsed.(stages{k}) = 0;
        active.(stages{k}) = [];
        counts.(stages{k}) = 0;
    end
    timer = struct();
    timer.is_be2_runtime_timer = true;
    timer.enabled = logical(get_field(opts, 'profile_runtime', false));
    timer.stages = stages;
    timer.elapsed = elapsed;
    timer.active = active;
    timer.counts = counts;
    timer.created_at = datetime("now");
    timer.overhead_note = ...
        "passive tic/toc diagnostics; does not modify solver state";
end

function timer = start_stage(timer, stage)
    validate_stage(timer, stage);
    if ~timer.enabled
        return;
    end
    timer.active.(stage) = tic;
end

function timer = stop_stage(timer, stage)
    validate_stage(timer, stage);
    if ~timer.enabled
        return;
    end
    handle = timer.active.(stage);
    if isempty(handle)
        return;
    end
    timer.elapsed.(stage) = timer.elapsed.(stage) + toc(handle);
    timer.counts.(stage) = timer.counts.(stage) + 1;
    timer.active.(stage) = [];
end

function timer = add_stage(timer, stage, value)
    validate_stage(timer, stage);
    if ~timer.enabled || ~isfinite(value) || value < 0
        return;
    end
    timer.elapsed.(stage) = timer.elapsed.(stage) + value;
    timer.counts.(stage) = timer.counts.(stage) + 1;
end

function timer = finalize_timer(timer)
    stages = timer.stages;
    total = timer.elapsed.run_total;
    if total <= 0
        total = sum_stage_values(timer.elapsed, stages);
    end
    fractions = struct();
    for k = 1:numel(stages)
        name = stages{k};
        if total > 0
            fractions.(name) = timer.elapsed.(name) ./ total;
        else
            fractions.(name) = NaN;
        end
    end
    timer.fractions = fractions;
end

function value = sum_stage_values(elapsed, stages)
    value = 0;
    for k = 1:numel(stages)
        x = elapsed.(stages{k});
        if isfinite(x)
            value = value + x;
        end
    end
end

function validate_stage(timer, stage)
    if ~isfield(timer.elapsed, stage)
        error('BE2_periodic_runtime_timer:BadStage', ...
            'unknown timer stage %s.', stage);
    end
end

function tf = is_timer(s)
    tf = isstruct(s) && isfield(s, 'is_be2_runtime_timer') && ...
        logical(s.is_be2_runtime_timer);
end

function names = stage_names()
    names = {'startup_total', 'closure_total', 'closure_pointwise_total', ...
        'residual_assembly_total', 'jvp_setup_total', 'gmres_total', ...
        'newton_total', 'projection_total', 'diagnostics_total', ...
        'export_total', 'step_total', 'inner_solver_total', 'run_total'};
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
