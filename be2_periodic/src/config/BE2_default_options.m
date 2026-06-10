function opts = BE2_default_options(opts)
%BE2_DEFAULT_OPTIONS Default numerical options for BE2 periodic tools.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end

    opts = set_default(opts, 'Nx', 16);
    opts = set_default(opts, 'Ny', 16);
    opts = set_default(opts, 'Lx', 2*pi);
    opts = set_default(opts, 'Ly', 2*pi);
    opts = set_default(opts, 'radau_nq', 5);
    opts = set_default(opts, 'debug_c24_zero', false);
    opts = set_default(opts, 'epsilon_projection', 1.0e-5);
    opts = set_default(opts, 'closure_diagnostics', false);
    opts = set_default(opts, 'closure_fail_on_error', true);
    opts = set_default(opts, 'closure_mode', "production");
    opts = set_default(opts, 'use_projected_qbar_everywhere', false);
    opts = set_default(opts, 'projection_mode', "cn_pressure_correction");
    opts = set_default(opts, 'print_stride', 1);
    opts = set_default(opts, 'save_stride', 0);
    opts = set_default(opts, 'profile_runtime', false);
    opts = set_default(opts, 'profile_fine_grained', false);
    opts = set_default(opts, 'profile_jvp', true);
    opts = set_default(opts, 'profile_gmres', true);
    opts = set_default(opts, 'profile_residual', true);
    opts = set_default(opts, 'profile_closure', true);
    opts = set_default(opts, 'profile_projection', true);
    opts = set_default(opts, 'profile_export', true);
    opts = set_default(opts, 'profile_jvp_substages', false);
    opts = set_default(opts, 'profile_allocation_audit', false);
    opts = set_default(opts, 'profile_id', "");
    opts = set_default(opts, 'profile_context_initialized', false);
    opts = set_default(opts, 'use_safe_cache', false);
    opts = set_default(opts, 'use_preallocation_buffers', false);
    opts = set_default(opts, 'use_safe_performance_prototype', false);
    opts = set_default(opts, 'safe_performance_selected_flags', strings(0, 1));
    opts = set_default(opts, 'use_constant_spectral_cache', false);
    opts = set_default(opts, 'use_shape_only_buffers', false);
    opts = set_default(opts, 'use_batch_export', false);
    opts = set_default(opts, 'diagnostic_sampling_stride', 1);
    opts = set_default(opts, 'profile_jvp_component_terms', false);
    opts = set_default(opts, 'use_round49_performance_prototype', false);
    opts = set_default(opts, 'round49_selected_flags', strings(0, 1));
    opts = set_default(opts, 'use_closure_parfor', false);
    opts = set_default(opts, 'closure_parallel_backend', "serial");
    opts = set_default(opts, 'closure_parfor_num_workers', []);
    opts = set_default(opts, 'closure_parfor_start_pool_if_missing', false);
    opts = set_default(opts, 'closure_parfor_include_pool_startup_time', true);
    opts = set_default(opts, 'use_step_local_closure_cache', false);
    opts = set_default(opts, 'use_step_local_derivative_cache', false);
    opts = set_default(opts, 'use_newton_local_jvp_cache', false);
    opts = set_default(opts, 'use_pointwise_tensor_block_jvp', false);
    opts = set_default(opts, 'use_expanded_pointwise_tensor_block_jvp', false);
    opts = set_default(opts, 'use_round52_pointwise_M_DIplus_jvp', false);
    opts = set_default(opts, 'use_round53_pointwise_closure_blocks', false);
    opts = set_default(opts, 'use_gmres_shape_buffers', false);
    opts = set_default(opts, 'use_P0_preconditioner', false);
    opts = set_default(opts, 'use_round51_preconditioner_smoke', false);
    opts = set_default(opts, 'use_round52_preconditioner', false);
    opts = set_default(opts, 'use_round52_preconditioner_smoke', false);
    opts = set_default(opts, 'round52_preconditioner_candidate', "none");

    opts = set_default(opts, 'picard_max_iter', 30);
    opts = set_default(opts, 'picard_res_tol', 1.0e-8);
    opts = set_default(opts, 'picard_omega_q', 0.2);
    opts = set_default(opts, 'picard_omega_v', 0.2);
    opts = set_default(opts, 'picard_min_alpha', 1.0e-12);
    opts = set_default(opts, 'picard_max_line_search', 50);
    opts = set_default(opts, 'picard_require_residual_decrease', true);
    opts = set_default(opts, 'initial_guess_theta', 0.0);
    opts = set_default(opts, 'admissibility_margin', 1.0e-10);
    opts = set_default(opts, 'q_boundary_warning_margin', 1.0e-3);

    opts = set_default(opts, 'gmres_restart', []);
    opts = set_default(opts, 'gmres_tol', 1.0e-6);
    opts = set_default(opts, 'gmres_maxit', 30);

    opts = set_default(opts, 'newton_min_alpha', 1.0e-12);
    opts = set_default(opts, 'newton_max_line_search', 50);
    opts = set_default(opts, 'newton_armijo_c', 1.0e-4);
    opts = set_default(opts, 'newton_require_residual_decrease', true);

    opts = set_default(opts, 'newton_smoke_max_iter', 6);
    opts = set_default(opts, 'newton_smoke_res_tol', 1.0e-10);
    opts = set_default(opts, 'newton_smoke_require_monotone', true);
    opts = set_default(opts, 'newton_smoke_min_reduction', 0.0);
end

function s = set_default(s, name, value)
    if ~isfield(s, name) || isempty(s.(name))
        s.(name) = value;
    end
end
