function diag = test_BE2_closure_bfgs_linesearch_solver()
%TEST_BE2_CLOSURE_BFGS_LINESEARCH_SOLVER Verify MATLAB-like closure BFGS.
    lambda = [0.12; -0.04; -0.08];
    s = 3/2 * lambda(1);
    b = 1/2 * (lambda(2) - lambda(3));
    a0 = initial_a(lambda);

    [a, info] = BE2_closure_bfgs_linesearch_solver(a0, s, b, struct());
    if ~info.success || info.grad_norm_final > info.tol
        error('test_BE2_closure_bfgs_linesearch_solver:NotConverged', ...
            'BFGS did not converge, reason=%s grad=%.16e.', ...
            info.reason, info.grad_norm_final);
    end
    if isempty(info.accepted_alpha_history) || any(info.accepted_alpha_history <= 0)
        error('test_BE2_closure_bfgs_linesearch_solver:BadAlpha', ...
            'accepted alpha history must be positive.');
    end
    [~, grad, mark] = quasi_entropy4(a, s, b);
    if mark ~= 1 || any(~isfinite(a)) || any(~isfinite(grad))
        error('test_BE2_closure_bfgs_linesearch_solver:InvalidFinalPoint', ...
            'final BFGS point is invalid.');
    end

    reset_opts = struct('closure_initial_inverse_hessian', zeros(3));
    [~, reset_info] = BE2_closure_bfgs_linesearch_solver(a0, s, b, reset_opts);
    if ~reset_info.success || reset_info.invalid_direction_count < 1
        error('test_BE2_closure_bfgs_linesearch_solver:ResetNotExercised', ...
            'zero inverse Hessian should trigger steepest-descent reset.');
    end

    diag = struct();
    diag.iter = info.iter;
    diag.grad_norm_final = info.grad_norm_final;
    diag.line_search_iterations = info.line_search_iterations;
    diag.min_alpha = min(info.accepted_alpha_history);
    diag.reset_invalid_direction_count = reset_info.invalid_direction_count;
end

function a0 = initial_a(lambda)
    theta = lambda(:) + 1/3;
    min_theta = min(theta);
    a0 = [theta(1) + theta(3) - min_theta; ...
          theta(2) + theta(3) - min_theta; ...
          2 * theta(3) - min_theta];
end
