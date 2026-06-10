function exports = BE2_batch_export_periodic_history(result, run_info, opts)
%BE2_BATCH_EXPORT_PERIODIC_HISTORY Batch-save compact periodic run output.
%   The full history remains available for safety summary and restart logic.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    if nargin < 2 || isempty(run_info)
        run_info = get_field(result, 'summary', struct());
    end
    if exist(opts.output_dir, 'dir') ~= 7
        mkdir(opts.output_dir);
    end

    policy = BE2_diagnostic_sampling_policy(opts);
    sampled_history = sample_history(result.history, policy);
    lightweight = struct();
    lightweight.saved_states_light = result.saved_states_light;
    lightweight.history = result.history;
    lightweight.sampled_history = sampled_history;
    lightweight.summary = result.summary;
    lightweight.run_info = run_info;
    lightweight.options = public_options(opts);
    lightweight.export_policy = policy;
    lightweight.params_summary = struct('dt', opts.dt);
    lightweight.has_heavy_closure_blocks = false;
    lightweight.pressure_diagnostic_only = true;
    lightweight.production_validated = false;

    output_path = fullfile(opts.output_dir, [char(opts.output_basename) '.mat']);
    prof = BE2_periodic_profile_context(opts);
    if prof.enabled && opts.profile_export
        t_save = tic;
        save(output_path, 'lightweight');
        elapsed = toc(t_save);
        BE2_periodic_profile_accumulator(prof, 'record', 'export', elapsed);
    else
        save(output_path, 'lightweight');
    end

    exports = struct();
    exports.output_path = output_path;
    exports.saved_state_count = numel(result.saved_states_light);
    exports.history_count = numel(result.history);
    exports.sampled_history_count = numel(sampled_history);
    exports.policy = policy;
    exports.reason = get_field(run_info, 'reason', '');
    exports.success = logical(get_field(run_info, 'success', false));
    exports.has_heavy_closure_blocks = false;
    exports.pressure_diagnostic_only = true;
    exports.production_validated = false;
end

function sampled = sample_history(history, policy)
    if isempty(history)
        sampled = history;
        return;
    end
    steps = [history.step];
    keep = false(size(steps));
    for k = 1:numel(steps)
        keep(k) = k == 1 || k == numel(steps) || ...
            mod(max(0, steps(k)), policy.stride) == 0 || ...
            ~logical(history(k).success);
    end
    sampled = history(keep);
end

function s = public_options(opts)
    names = {'Nx', 'Ny', 'Lx', 'Ly', 'dt', 'T', 'num_steps', ...
        'initial_case', 'startup_policy', 'closure_mode', ...
        'output_stride', 'save_restart_history', 'use_batch_export', ...
        'diagnostic_sampling_stride', 'pressure_diagnostic_only', ...
        'production_candidate', 'production_validated'};
    s = struct();
    for k = 1:numel(names)
        if isfield(opts, names{k})
            s.(names{k}) = opts.(names{k});
        end
    end
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
