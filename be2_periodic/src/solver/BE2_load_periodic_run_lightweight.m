function loaded = BE2_load_periodic_run_lightweight(path)
%BE2_LOAD_PERIODIC_RUN_LIGHTWEIGHT Load compact periodic run output.
    if nargin < 1 || isempty(path)
        error('BE2_load_periodic_run_lightweight:MissingPath', ...
            'a lightweight MAT path is required.');
    end
    data = load(char(path));
    if ~isfield(data, 'lightweight') || ~isstruct(data.lightweight)
        error('BE2_load_periodic_run_lightweight:InvalidFile', ...
            'file does not contain a lightweight periodic run.');
    end
    lw = data.lightweight;
    required = {'saved_states_light', 'history', 'summary', ...
        'options', 'params_summary'};
    for k = 1:numel(required)
        if ~isfield(lw, required{k})
            error('BE2_load_periodic_run_lightweight:MissingField', ...
                'lightweight.%s is missing.', required{k});
        end
    end
    if isempty(lw.saved_states_light)
        error('BE2_load_periodic_run_lightweight:NoSavedStates', ...
            'lightweight output has no saved states.');
    end

    loaded = lw;
    loaded.path = char(path);
    loaded.final_state = lw.saved_states_light(end);
    loaded.has_restart_history = isfield(loaded.final_state, 'q_prev') && ...
        isfield(loaded.final_state, 'v_prev');
    loaded.has_heavy_closure_blocks = has_any_field(lw, ...
        {'M', 'M_inv', 'N', 'M4', 'closure_heavy_blocks', 'J', 'Krylov'});
end

function tf = has_any_field(s, names)
    tf = false;
    if ~isstruct(s)
        return;
    end
    for k = 1:numel(names)
        if isfield(s, names{k})
            tf = true;
            return;
        end
    end
end
