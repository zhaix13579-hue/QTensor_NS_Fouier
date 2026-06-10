function diagnostics = run_initial_profile_case(profile, init_opts, overrides)
%RUN_INITIAL_PROFILE_CASE  Shared launcher used by the clickable scripts.

    if nargin < 2 || isempty(init_opts)
        init_opts = struct();
    end
    if nargin < 3 || isempty(overrides)
        overrides = struct();
    end

    this_dir = fileparts(mfilename('fullpath'));
    matlab_dir = fileparts(this_dir);
    addpath(matlab_dir);

    [params, run_opts, solver_opts, default_init_opts] = initial_profile_run_defaults(profile);
    init_opts = merge_structs(default_init_opts, init_opts);

    if isfield(overrides, 'params')
        params = merge_structs(params, overrides.params);
    end
    if isfield(overrides, 'run_opts')
        run_opts = merge_structs(run_opts, overrides.run_opts);
    end
    if isfield(overrides, 'solver_opts')
        solver_opts = merge_structs(solver_opts, overrides.solver_opts);
    end

    fprintf('Running initial profile: %s\n', params.initial_profile);
    fprintf('Output directory: %s\n', run_opts.step_output_dir);

    diagnostics = run_dirichlet_legendre_case(params, run_opts, solver_opts, init_opts);
end

function out = merge_structs(base, override)
    out = base;
    if isempty(override)
        return;
    end
    names = fieldnames(override);
    for k = 1:numel(names)
        out.(names{k}) = override.(names{k});
    end
end
