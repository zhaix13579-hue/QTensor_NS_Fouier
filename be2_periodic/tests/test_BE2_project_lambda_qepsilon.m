function diag = test_BE2_project_lambda_qepsilon()
%TEST_BE2_PROJECT_LAMBDA_QEPSILON Cover all seven projection regions.
    epsilon = 1.0e-2;
    c = BE2_qepsilon_constants(epsilon);
    L = c.L;
    C = [
        0.10,        -0.05,       1;
        0.00,         L - 0.10,   2;
        L - 0.10,     0.00,       3;
        0.25,         0.20,       4;
       -0.60,         0.80,       5;
       -0.50,        -0.50,       6;
        0.80,        -0.30,       7];

    region_seen = zeros(1, 7);
    max_sum_error = 0;
    max_bound_error = 0;
    max_idempotence_error = 0;
    feasible_change = NaN;

    for row = 1:size(C, 1)
        lambda = [C(row, 1); C(row, 2); -C(row, 1)-C(row, 2)];
        expected_region = C(row, 3);
        [lambda_proj, info] = BE2_project_lambda_qepsilon(lambda, epsilon);
        region_seen(info.region_id) = region_seen(info.region_id) + 1;

        if info.region_id ~= expected_region
            error('test_BE2_project_lambda_qepsilon:Failed', ...
                'expected region %d but got %d', expected_region, info.region_id);
        end

        sum_error = abs(sum(lambda_proj));
        lower_error = max(c.L - lambda_proj);
        upper_error = max(lambda_proj - c.U);
        bound_error = max([0; lower_error; upper_error]);
        [lambda_twice, ~] = BE2_project_lambda_qepsilon(lambda_proj, epsilon);
        idempotence_error = norm(lambda_twice - lambda_proj, inf);

        if sum_error > 5e-15 || bound_error > 5e-14 || idempotence_error > 5e-14
            error('test_BE2_project_lambda_qepsilon:Failed', ...
                'region %d invalid: sum %.3e, bound %.3e, idem %.3e', ...
                expected_region, sum_error, bound_error, idempotence_error);
        end

        if expected_region == 1
            feasible_change = norm(lambda_proj - lambda, inf);
            if feasible_change > 5e-15 || info.projected
                error('test_BE2_project_lambda_qepsilon:Failed', ...
                    'region 1 feasible point changed by %.16e', feasible_change);
            end
        elseif ~info.projected
            error('test_BE2_project_lambda_qepsilon:Failed', ...
                'region %d should have projected', expected_region);
        end

        max_sum_error = max(max_sum_error, sum_error);
        max_bound_error = max(max_bound_error, bound_error);
        max_idempotence_error = max(max_idempotence_error, idempotence_error);
    end

    if any(region_seen ~= 1)
        error('test_BE2_project_lambda_qepsilon:Failed', ...
            'seven-region coverage failed: %s', mat2str(region_seen));
    end

    diag = struct();
    diag.epsilon_projection = epsilon;
    diag.region_seen = region_seen;
    diag.max_sum_error = max_sum_error;
    diag.max_bound_error = max_bound_error;
    diag.max_idempotence_error = max_idempotence_error;
    diag.feasible_change_inf = feasible_change;
end

