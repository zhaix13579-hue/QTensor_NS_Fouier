function opts = BE2_configure_round49_optimization_case(raw, case_def)
%BE2_CONFIGURE_ROUND49_OPTIMIZATION_CASE Apply one Round 49 opt-in case.
    if nargin < 1 || isempty(raw)
        raw = struct();
    end
    if nargin < 2 || isempty(case_def)
        case_def = struct('name', "baseline", 'flags', strings(0, 1));
    end
    opts = raw;
    opts.use_round49_performance_prototype = false;
    opts.round49_selected_flags = strings(0, 1);
    opts.use_closure_parfor = false;
    opts.closure_parallel_backend = "serial";
    opts.closure_parfor_num_workers = [];
    opts.use_step_local_closure_cache = false;
    opts.use_step_local_derivative_cache = false;
    opts.use_newton_local_jvp_cache = false;
    opts.use_pointwise_tensor_block_jvp = false;
    opts.use_gmres_shape_buffers = false;
    opts.use_shape_only_buffers = false;
    opts.use_preallocation_buffers = false;
    opts.use_safe_performance_prototype = false;
    opts.use_safe_cache = false;
    opts.round49_case_name = string(case_def.name);

    flags = string(case_def.flags);
    flags = flags(strlength(flags) > 0);
    if ~isempty(flags)
        opts = BE2_enable_round49_performance_prototype(opts, flags);
    else
        opts = BE2_make_periodic_solver_options(opts);
    end
    opts.round49_case_name = string(case_def.name);
    opts.production_validated = false;
    opts.pressure_diagnostic_only = true;
end
