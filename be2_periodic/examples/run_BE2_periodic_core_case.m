function [result, run_info, opts] = run_BE2_periodic_core_case(varargin)
%RUN_BE2_PERIODIC_CORE_CASE Run a small periodic second-order BE2 core case.
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(fullfile(root, 'src')));

    raw = default_core_options(root);
    raw = merge_struct(raw, parse_overrides(varargin{:}));
    opts = BE2_make_periodic_solver_options(raw);
    [result, run_info] = BE2_run_periodic_case(opts);

    fprintf('core_case success=%d reason=%s completed=%d output=%s\n', ...
        double(run_info.success), char(run_info.reason), ...
        run_info.num_steps_completed, get_output_path(result));
end

function raw = default_core_options(root)
    raw = struct();
    raw.Nx = 4;
    raw.Ny = 4;
    raw.dt = 1.0e-3;
    raw.num_steps = 3;
    raw.initial_case = "case_03_mixed_qv_smooth";
    raw.startup_policy = "full_parameter_first_order_startup";
    raw.closure_mode = "production";
    raw.save_lightweight = true;
    raw.output_stride = 1;
    raw.output_dir = fullfile(root, 'output', 'core_cases');
    raw.output_basename = 'periodic_BE2_core_case_n4';
    raw.history_csv_basename = 'periodic_BE2_core_case_history';
    raw.record_closure_diagnostics = true;
    raw.save_heavy_closure_blocks = false;
    raw.use_step_local_closure_cache = true;
    raw.use_step_local_derivative_cache = true;
    raw.use_round53_pointwise_closure_blocks = true;
    raw.use_closure_parfor = false;
    raw.closure_parallel_backend = "serial";
    raw.use_batch_export = false;
    raw.profile_runtime = false;
    raw.diagnostic_sampling_stride = 1;
end

function overrides = parse_overrides(varargin)
    if nargin == 0
        overrides = struct();
    elseif nargin == 1 && isstruct(varargin{1})
        overrides = varargin{1};
    elseif mod(nargin, 2) == 0
        overrides = struct();
        for k = 1:2:nargin
            overrides.(char(varargin{k})) = varargin{k + 1};
        end
    else
        error('run_BE2_periodic_core_case:InvalidInputs', ...
            'use a struct or name/value pairs.');
    end
end

function out = merge_struct(base, overrides)
    out = base;
    names = fieldnames(overrides);
    for k = 1:numel(names)
        out.(names{k}) = overrides.(names{k});
    end
end

function text = get_output_path(result)
    if isstruct(result) && isfield(result, 'output_path') && ...
            ~isempty(result.output_path)
        text = char(result.output_path);
    else
        text = '';
    end
end
