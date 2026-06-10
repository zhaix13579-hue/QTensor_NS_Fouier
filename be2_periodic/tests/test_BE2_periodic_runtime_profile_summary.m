function diag = test_BE2_periodic_runtime_profile_summary()
%TEST_BE2_PERIODIC_RUNTIME_PROFILE_SUMMARY Round 39 runtime profile.
    opts = BE2_make_periodic_solver_options(struct('Nx', 4, 'Ny', 4, ...
        'num_steps', 2, 'save_lightweight', false));
    [result, run_info] = BE2_run_periodic_case(opts);
    if ~run_info.success
        error('test_BE2_periodic_runtime_profile_summary:RunFailed', ...
            'source run failed.');
    end
    profile = BE2_periodic_runtime_profile_summary(result, opts);
    require_finite_profile(profile);

    suite = struct();
    suite.runtime_total = 3.0;
    suite.cases = repmat(struct('num_steps', 2, 'runtime_total', 1.5, ...
        'mean_newton_iterations', 2, 'max_newton_iterations', 3, ...
        'mean_gmres_iterations', 4, 'max_gmres_iterations', 5, ...
        'max_closure_iter', 6, 'max_closure_grad_norm', 7.0e-8, ...
        'closure_failure_count', 0, 'newton_failure_count', 0), 2, 1);
    suite_profile = BE2_periodic_runtime_profile_summary(suite, struct());
    require_finite_profile(suite_profile);

    diag = struct();
    diag.total_runtime = profile.total_runtime;
    diag.runtime_per_step = profile.runtime_per_step;
    diag.max_runtime_step = profile.max_runtime_step;
    diag.mean_newton_iterations = profile.mean_newton_iterations;
    diag.max_newton_iterations = profile.max_newton_iterations;
    diag.mean_gmres_iterations = profile.mean_gmres_iterations;
    diag.max_gmres_iterations = profile.max_gmres_iterations;
    diag.mean_closure_iter = profile.mean_closure_iter;
    diag.max_closure_iter = profile.max_closure_iter;
    diag.max_closure_grad_norm = profile.max_closure_grad_norm;
    diag.closure_failure_count = profile.closure_failure_count;
    diag.newton_failure_count = profile.newton_failure_count;
    diag.suite_total_runtime = suite_profile.total_runtime;
end

function require_finite_profile(profile)
    required = {'total_runtime', 'runtime_per_step', 'max_runtime_step', ...
        'mean_newton_iterations', 'max_newton_iterations', ...
        'mean_gmres_iterations', 'max_gmres_iterations', ...
        'mean_closure_iter', 'max_closure_iter', ...
        'max_closure_grad_norm', 'closure_failure_count', ...
        'newton_failure_count'};
    for k = 1:numel(required)
        name = required{k};
        if ~isfield(profile, name) || ~isfinite(profile.(name)) || ...
                profile.(name) < 0
            error('test_BE2_periodic_runtime_profile_summary:BadProfile', ...
                'profile.%s must be finite and nonnegative.', name);
        end
    end
    if ~profile.pressure_diagnostic_only
        error('test_BE2_periodic_runtime_profile_summary:PressurePolicy', ...
            'pressure must remain diagnostic-only.');
    end
end
