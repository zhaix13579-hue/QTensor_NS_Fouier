function hist = BE2_per_step_velocity_history(run_output, ops, params, opts)
%BE2_PER_STEP_VELOCITY_HISTORY Extract lightweight per-step velocity history.
    if nargin < 2 || isempty(ops)
        ops = struct(); %#ok<NASGU>
    end
    if nargin < 3 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 4 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    source = extract_history(run_output);
    n = numel(get_history_field(source, 'residual_reduction_ratio'));

    hist = struct();
    hist.step = column_or_default(source, 'step', (1:n).');
    hist.t = column_or_default(source, 't', NaN(n, 1));
    hist.vtilde_norm = column_or_default(source, 'vtilde_norm', NaN(n, 1));
    hist.vprojected_norm = column_or_default(source, 'vprojected_norm', NaN(n, 1));
    hist.projection_correction_norm = column_or_default(source, 'projection_correction_norm', NaN(n, 1));
    hist.div_vtilde = column_or_default(source, 'div_vtilde', ...
        column_or_default(source, 'div_before_projection', NaN(n, 1)));
    hist.div_vprojected = column_or_default(source, 'div_vprojected', ...
        column_or_default(source, 'div_after_projection', NaN(n, 1)));
    hist.pressure_mean = column_or_default(source, 'pressure_mean', NaN(n, 1));
    hist.q_margin = column_or_default(source, 'q_distance_to_lower', NaN(n, 1));
    hist.residual_reduction_ratio = column_or_default(source, ...
        'residual_reduction_ratio', NaN(n, 1));
    hist.has_heavy_closure_blocks = has_heavy_fields(source);
end

function history = extract_history(input)
    if isstruct(input) && isfield(input, 'history')
        history = input.history;
    elseif isstruct(input) && isfield(input, 'run_outputs')
        history = input.run_outputs{1}.history;
    else
        error('BE2_per_step_velocity_history:MissingHistory', ...
            'input must contain a short smoke history.');
    end
end

function value = get_history_field(history, name)
    if isfield(history, name)
        value = history.(name);
    else
        value = [];
    end
end

function value = column_or_default(history, name, fallback)
    value = fallback;
    if isfield(history, name) && ~isempty(history.(name))
        value = history.(name)(:);
    end
end

function tf = has_heavy_fields(s)
    names = lower(fieldnames(s));
    tf = any(contains(names, 'closure')) || any(contains(names, 'ctx'));
end
