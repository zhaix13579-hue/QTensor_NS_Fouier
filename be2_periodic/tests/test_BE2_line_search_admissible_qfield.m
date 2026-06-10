function diag = test_BE2_line_search_admissible_qfield()
%TEST_BE2_LINE_SEARCH_ADMISSIBLE_QFIELD Tests q admissibility backtracking.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    opts = BE2_default_options(struct('admissibility_margin', 1e-10, ...
        'picard_min_alpha', 1e-12, 'picard_max_line_search', 50));

    q_base = zeros(ops.Ny, ops.Nx, 5);
    q_base(:, :, 1) = 0.03;
    q_ok = q_base;
    q_ok(:, :, 2) = 0.02;
    [q_trial_ok, alpha_ok, info_ok] = BE2_line_search_admissible_qfield(q_base, q_ok, opts);
    assert_below(abs(alpha_ok - 1), 0, 'admissible alpha');
    assert_below(norm(q_trial_ok(:) - q_ok(:), inf), 0, 'admissible proposal');
    if ~info_ok.success
        error('test_BE2_line_search_admissible_qfield:AcceptFailed', ...
            'admissible proposal should be accepted.');
    end

    q_bad = q_base;
    q_bad(:, :, 1) = 1.20;
    [q_trial, alpha, info] = BE2_line_search_admissible_qfield(q_base, q_bad, opts);
    if ~info.success || alpha >= 1
        error('test_BE2_line_search_admissible_qfield:BacktrackFailed', ...
            'line search should accept a reduced alpha.');
    end
    [trial_ok, ~] = BE2_is_qfield_admissible(q_trial, opts);
    if ~trial_ok
        error('test_BE2_line_search_admissible_qfield:TrialNotAdmissible', ...
            'accepted line-search trial is inadmissible.');
    end
    line_error = norm(q_trial(:) - (q_base(:) + alpha * (q_bad(:) - q_base(:))), inf);
    assert_below(line_error, 0, 'line-segment update');

    q_bad_base = q_bad;
    q_worse = q_bad;
    q_worse(:, :, 1) = 1.30;
    [q_fail, alpha_fail, info_fail] = BE2_line_search_admissible_qfield(q_bad_base, q_worse, opts);
    if info_fail.success
        error('test_BE2_line_search_admissible_qfield:UnexpectedSuccess', ...
            'inadmissible base-to-proposal segment should fail.');
    end
    fail_line_error = norm(q_fail(:) - (q_bad_base(:) + alpha_fail * (q_worse(:) - q_bad_base(:))), inf);
    assert_below(fail_line_error, 0, 'failed line-segment update');

    diag = struct();
    diag.alpha_admissible = alpha_ok;
    diag.alpha_backtracked = alpha;
    diag.backtrack_iterations = info.iterations;
    diag.failed_success_flag = info_fail.success;
    diag.failed_alpha = alpha_fail;
    diag.line_error = line_error;
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_line_search_admissible_qfield:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
