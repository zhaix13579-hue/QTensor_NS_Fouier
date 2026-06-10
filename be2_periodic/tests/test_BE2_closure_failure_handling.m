function diag = test_BE2_closure_failure_handling()
%TEST_BE2_CLOSURE_FAILURE_HANDLING Verify explicit closure failure reasons.
    opts = BE2_default_options(struct('closure_fail_on_error', false));

    Q_bad = builtin('diag', [0.80, -0.20, -0.60]);
    [bad_closure, bad_info] = BE2_closure_solve_from_q(Q_bad, opts);
    if bad_info.status ~= "failed" || bad_info.failure_reason ~= "q_not_admissible"
        error('test_BE2_closure_failure_handling:BadInvalidQReason', ...
            'invalid q should fail with q_not_admissible.');
    end
    if ~all(isnan(bad_closure.M(:)))
        error('test_BE2_closure_failure_handling:BadInvalidClosure', ...
            'invalid closure should contain NaN blocks.');
    end

    [~, init_info] = BE2_closure_bfgs_linesearch_solver([-10; -10; -10], ...
        0.1, 0.02, struct());
    if init_info.status ~= "failed" || ~strcmp(init_info.reason, 'initial_point_invalid')
        error('test_BE2_closure_failure_handling:BadInitialReason', ...
            'invalid a0 should fail with initial_point_invalid.');
    end

    phi = @(alpha) alpha;
    dif = @(alpha) 1 + alpha;
    mark = @(alpha) alpha == 0;
    [alpha, ls_info] = BE2_closure_line_search_wolfe(phi, dif, mark, struct());
    if alpha ~= 0 || ~ls_info.failure
        error('test_BE2_closure_failure_handling:BadLineSearchFailure', ...
            'line search should fail when no positive admissible alpha exists.');
    end

    nan_phi = @(alpha) NaN + alpha;
    good_dif = @(alpha) -1 + alpha;
    good_mark = @(alpha) true;
    [alpha_nan, nan_info] = BE2_closure_line_search_wolfe(nan_phi, good_dif, good_mark, struct());
    if alpha_nan ~= 0 || ~nan_info.failure
        error('test_BE2_closure_failure_handling:BadNaNFailure', ...
            'NaN objective should produce explicit line-search failure.');
    end

    lambda = [0.08; -0.02; -0.06];
    s = 3/2 * lambda(1);
    b = 1/2 * (lambda(2) - lambda(3));
    [~, max_info] = BE2_closure_bfgs_linesearch_solver(initial_a(lambda), ...
        s, b, struct('closure_bfgs_max_iteration', 0));
    if max_info.status ~= "failed" || ~strcmp(max_info.reason, 'max_iteration_reached')
        error('test_BE2_closure_failure_handling:BadMaxIterReason', ...
            'max_iteration=0 should report max_iteration_reached.');
    end

    Q_near = builtin('diag', [0.55, -0.24, -0.31]);
    [near_closure, near_info] = BE2_closure_solve_from_q(Q_near, opts);
    if near_info.status ~= "converged" || any(~isfinite(near_closure.M(:)))
        error('test_BE2_closure_failure_handling:NearBoundaryFailed', ...
            'near-boundary admissible q should solve in this smoke test.');
    end

    diag = struct();
    diag.invalid_q_reason = bad_info.failure_reason;
    diag.invalid_a0_reason = init_info.reason;
    diag.line_search_failure_reason = ls_info.reason;
    diag.nan_failure_reason = nan_info.reason;
    diag.max_iteration_reason = max_info.reason;
    diag.near_boundary_iter = near_info.bfgs.iter;
    diag.near_boundary_grad_norm = near_info.bfgs.grad_norm_final;
end

function a0 = initial_a(lambda)
    theta = lambda(:) + 1/3;
    min_theta = min(theta);
    a0 = [theta(1) + theta(3) - min_theta; ...
          theta(2) + theta(3) - min_theta; ...
          2 * theta(3) - min_theta];
end
