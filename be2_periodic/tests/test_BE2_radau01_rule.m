function diag = test_BE2_radau01_rule()
%TEST_BE2_RADAU01_RULE Verify right Gauss-Radau rules.
    nqs = [1, 2, 3, 5];
    max_endpoint_error = 0;
    max_weight_sum_error = 0;
    max_poly_error = 0;
    min_weight = inf;

    table = zeros(numel(nqs), 4);
    for idx = 1:numel(nqs)
        nq = nqs(idx);
        [s, w] = BE2_radau01_rule(nq);
        s = s(:);
        w = w(:);

        endpoint_error = abs(s(end) - 1);
        weight_sum_error = abs(sum(w) - 1);
        node_range_error = max([max(s - 1), max(-s), 0]);
        sorted_error = max([0; -diff(s)]);
        this_poly_error = 0;
        for k = 0:(2*nq - 2)
            exact = 1 / (k + 1);
            approx = sum(w .* (s .^ k));
            this_poly_error = max(this_poly_error, abs(approx - exact));
        end

        if endpoint_error > 5e-15 || weight_sum_error > 5e-14 || ...
                node_range_error > 5e-14 || sorted_error > 5e-14 || ...
                any(w <= 0) || this_poly_error > 2e-12
            error('test_BE2_radau01_rule:Failed', ...
                'Radau nq=%d failed: endpoint %.3e, sum %.3e, range %.3e, sorted %.3e, poly %.3e', ...
                nq, endpoint_error, weight_sum_error, node_range_error, sorted_error, this_poly_error);
        end

        max_endpoint_error = max(max_endpoint_error, endpoint_error);
        max_weight_sum_error = max(max_weight_sum_error, weight_sum_error);
        max_poly_error = max(max_poly_error, this_poly_error);
        min_weight = min(min_weight, min(w));
        table(idx, :) = [nq, endpoint_error, weight_sum_error, this_poly_error];
    end

    diag = struct();
    diag.max_endpoint_error = max_endpoint_error;
    diag.max_weight_sum_error = max_weight_sum_error;
    diag.max_polynomial_error = max_poly_error;
    diag.min_weight = min_weight;
    diag.polynomial_accuracy_table = table;
end

