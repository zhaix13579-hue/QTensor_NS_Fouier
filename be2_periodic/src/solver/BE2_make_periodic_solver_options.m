function opts = BE2_make_periodic_solver_options(varargin)
%BE2_MAKE_PERIODIC_SOLVER_OPTIONS Production-candidate periodic solver options.
%   This interface standardizes a short periodic BE2 workflow.  It maps the
%   user-facing options onto the already-tested residual/JVP/startup helpers.
    raw = parse_inputs(varargin{:});

    opts = struct();
    opts.Nx = get_value(raw, 'Nx', 4);
    opts.Ny = get_value(raw, 'Ny', opts.Nx);
    opts.Lx = get_value(raw, 'Lx', 2*pi);
    opts.Ly = get_value(raw, 'Ly', 2*pi);
    opts.dt = get_value(raw, 'dt', 1.0e-3);
    opts.T = get_value(raw, 'T', []);
    opts.num_steps = get_value(raw, 'num_steps', []);
    if isempty(opts.num_steps)
        if isempty(opts.T)
            opts.num_steps = 3;
            opts.T = opts.num_steps * opts.dt;
        else
            opts.num_steps = max(1, round(opts.T / opts.dt));
        end
    end
    if isempty(opts.T)
        opts.T = opts.num_steps * opts.dt;
    end

    opts.initial_case = string(get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth"));
    opts.startup_policy = string(get_value(raw, 'startup_policy', ...
        "full_parameter_first_order_startup"));
    opts.closure_mode = string(get_value(raw, 'closure_mode', "production"));
    opts.newton_tol = get_value(raw, 'newton_tol', 1.0e-10);
    opts.newton_abs_tol = get_value(raw, 'newton_abs_tol', 1.0e-12);
    opts.gmres_tol = get_value(raw, 'gmres_tol', 1.0e-7);
    opts.gmres_maxit = get_value(raw, 'gmres_maxit', 30);
    opts.max_newton_iter = get_value(raw, 'max_newton_iter', 6);
    opts.q_line_search_enabled = get_value(raw, 'q_line_search_enabled', true);
    opts.residual_line_search_enabled = get_value(raw, ...
        'residual_line_search_enabled', true);
    opts.output_stride = get_value(raw, 'output_stride', 1);
    opts.save_lightweight = get_value(raw, 'save_lightweight', true);
    opts.save_restart_history = get_value(raw, 'save_restart_history', false);
    opts.output_dir = get_value(raw, 'output_dir', default_output_dir());
    opts.export_dir = get_value(raw, 'export_dir', default_export_dir());
    opts.output_basename = get_value(raw, 'output_basename', 'periodic_run_lightweight');
    opts.history_csv_basename = get_value(raw, 'history_csv_basename', ...
        'periodic_solver_history');
    opts.stop_on_closure_failure = get_value(raw, 'stop_on_closure_failure', true);
    opts.stop_on_newton_failure = get_value(raw, 'stop_on_newton_failure', true);
    opts.stop_on_q_inadmissible = get_value(raw, 'stop_on_q_inadmissible', true);
    opts.pressure_zero_mean = get_value(raw, 'pressure_zero_mean', true);
    opts.record_closure_diagnostics = get_value(raw, ...
        'record_closure_diagnostics', true);
    opts.save_heavy_closure_blocks = get_value(raw, ...
        'save_heavy_closure_blocks', false);
    opts.profile_runtime = get_value(raw, 'profile_runtime', false);
    opts.profile_fine_grained = get_value(raw, 'profile_fine_grained', false);
    opts.profile_jvp = get_value(raw, 'profile_jvp', true);
    opts.profile_gmres = get_value(raw, 'profile_gmres', true);
    opts.profile_residual = get_value(raw, 'profile_residual', true);
    opts.profile_closure = get_value(raw, 'profile_closure', true);
    opts.profile_projection = get_value(raw, 'profile_projection', true);
    opts.profile_export = get_value(raw, 'profile_export', true);
    opts.profile_jvp_substages = get_value(raw, ...
        'profile_jvp_substages', false);
    opts.profile_allocation_audit = get_value(raw, ...
        'profile_allocation_audit', false);
    opts.profile_id = get_value(raw, 'profile_id', "");
    opts.profile_context_initialized = get_value(raw, ...
        'profile_context_initialized', false);
    opts.use_safe_cache = get_value(raw, 'use_safe_cache', false);
    opts.use_preallocation_buffers = get_value(raw, ...
        'use_preallocation_buffers', false);
    opts.use_safe_performance_prototype = get_value(raw, ...
        'use_safe_performance_prototype', false);
    opts.safe_performance_selected_flags = get_value(raw, ...
        'safe_performance_selected_flags', strings(0, 1));
    opts.use_constant_spectral_cache = get_value(raw, ...
        'use_constant_spectral_cache', false);
    opts.use_shape_only_buffers = get_value(raw, ...
        'use_shape_only_buffers', false);
    opts.use_batch_export = get_value(raw, 'use_batch_export', false);
    opts.diagnostic_sampling_stride = get_value(raw, ...
        'diagnostic_sampling_stride', 1);
    opts.profile_jvp_component_terms = get_value(raw, ...
        'profile_jvp_component_terms', false);
    opts.use_round49_performance_prototype = get_value(raw, ...
        'use_round49_performance_prototype', false);
    opts.round49_selected_flags = get_value(raw, ...
        'round49_selected_flags', strings(0, 1));
    opts.use_closure_parfor = get_value(raw, 'use_closure_parfor', false);
    opts.closure_parallel_backend = string(get_value(raw, ...
        'closure_parallel_backend', "serial"));
    opts.closure_parfor_num_workers = get_value(raw, ...
        'closure_parfor_num_workers', []);
    opts.closure_parfor_start_pool_if_missing = get_value(raw, ...
        'closure_parfor_start_pool_if_missing', false);
    opts.closure_parfor_include_pool_startup_time = get_value(raw, ...
        'closure_parfor_include_pool_startup_time', true);
    opts.use_step_local_closure_cache = get_value(raw, ...
        'use_step_local_closure_cache', false);
    opts.use_step_local_derivative_cache = get_value(raw, ...
        'use_step_local_derivative_cache', false);
    opts.use_newton_local_jvp_cache = get_value(raw, ...
        'use_newton_local_jvp_cache', false);
    opts.use_pointwise_tensor_block_jvp = get_value(raw, ...
        'use_pointwise_tensor_block_jvp', false);
    opts.use_expanded_pointwise_tensor_block_jvp = get_value(raw, ...
        'use_expanded_pointwise_tensor_block_jvp', false);
    opts.use_round52_pointwise_M_DIplus_jvp = get_value(raw, ...
        'use_round52_pointwise_M_DIplus_jvp', false);
    opts.use_round53_pointwise_closure_blocks = get_value(raw, ...
        'use_round53_pointwise_closure_blocks', false);
    opts.use_gmres_shape_buffers = get_value(raw, ...
        'use_gmres_shape_buffers', false);
    opts.use_P0_preconditioner = get_value(raw, ...
        'use_P0_preconditioner', false);
    opts.use_round51_preconditioner_smoke = get_value(raw, ...
        'use_round51_preconditioner_smoke', false);
    opts.use_round52_preconditioner = get_value(raw, ...
        'use_round52_preconditioner', false);
    opts.use_round52_preconditioner_smoke = get_value(raw, ...
        'use_round52_preconditioner_smoke', false);
    opts.round52_preconditioner_candidate = string(get_value(raw, ...
        'round52_preconditioner_candidate', "none"));
    opts.divergence_failure_threshold = get_value(raw, ...
        'divergence_failure_threshold', Inf);
    opts.threshold_max_div_after_projection = get_value(raw, ...
        'threshold_max_div_after_projection', 1.0e-6);
    opts.threshold_min_q_margin = get_value(raw, ...
        'threshold_min_q_margin', 1.0e-6);
    opts.warning_max_closure_grad_norm = get_value(raw, ...
        'warning_max_closure_grad_norm', 1.0e-5);
    opts.warning_max_closure_iter = get_value(raw, ...
        'warning_max_closure_iter', 80);
    opts.warning_max_residual_reduction_ratio = get_value(raw, ...
        'warning_max_residual_reduction_ratio', 1.0e-6);
    opts.warning_pressure_mean = get_value(raw, ...
        'warning_pressure_mean', 1.0e-10);
    opts.debug_force_closure_failure = get_value(raw, ...
        'debug_force_closure_failure', false);
    opts.rho_s = get_value(raw, 'rho_s', []);
    opts.eta = get_value(raw, 'eta', []);
    opts.c = get_value(raw, 'c', []);
    opts.zeta = get_value(raw, 'zeta', []);
    opts.I22 = get_value(raw, 'I22', []);
    opts.m0 = get_value(raw, 'm0', []);
    opts.c02 = get_value(raw, 'c02', []);
    opts.c21 = get_value(raw, 'c21', []);
    opts.c22 = get_value(raw, 'c22', []);
    opts.c24 = get_value(raw, 'c24', []);

    opts.production_candidate = true;
    opts.production_validated = false;
    opts.pressure_diagnostic_only = true;
    opts.uses_finite_difference_jvp = false;
    opts.uses_residual_differencing_matvec = false;
    opts.description = 'production-candidate periodic solver interface';

    opts = BE2_default_options(opts);
    if opts.use_safe_performance_prototype
        if isempty(opts.safe_performance_selected_flags)
            opts = BE2_enable_safe_performance_prototype(opts);
        else
            opts = BE2_enable_safe_performance_prototype(opts, ...
                opts.safe_performance_selected_flags);
        end
    end
    if opts.use_round49_performance_prototype
        if isempty(opts.round49_selected_flags)
            opts = BE2_enable_round49_performance_prototype(opts);
        else
            opts = BE2_enable_round49_performance_prototype(opts, ...
                opts.round49_selected_flags);
        end
    end
    opts.closure_mode = string(opts.closure_mode);
    opts.closure_diagnostics = opts.record_closure_diagnostics;
    opts.closure_fail_on_error = opts.stop_on_closure_failure;
    opts.newton_smoke_max_iter = opts.max_newton_iter;
    opts.newton_smoke_res_tol = opts.newton_tol;
    opts.newton_smoke_require_monotone = opts.residual_line_search_enabled;
    opts.newton_require_residual_decrease = opts.residual_line_search_enabled;
    opts.gmres_tol = opts.gmres_tol;
    opts.gmres_maxit = opts.gmres_maxit;
    opts.step1_startup_formula = 'full_parameter_first_order';
end

function raw = parse_inputs(varargin)
    if nargin == 0
        raw = struct();
    elseif nargin == 1 && isstruct(varargin{1})
        raw = varargin{1};
    elseif mod(nargin, 2) == 0
        raw = struct();
        for k = 1:2:nargin
            raw.(varargin{k}) = varargin{k + 1};
        end
    else
        error('BE2_make_periodic_solver_options:InvalidInputs', ...
            'use a struct or name/value pairs.');
    end
end

function value = get_value(s, name, default_value)
    if isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function out = default_output_dir()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    out = fullfile(root, 'reports', 'periodic_solver_runs');
end

function out = default_export_dir()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    out = fullfile(root, 'reports');
end
