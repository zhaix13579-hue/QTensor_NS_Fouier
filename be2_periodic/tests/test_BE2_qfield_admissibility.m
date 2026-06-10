function diag = test_BE2_qfield_admissibility()
%TEST_BE2_QFIELD_ADMISSIBILITY Tests physical q-field eigenvalue checks.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    opts = BE2_default_options(struct('admissibility_margin', 1e-10));

    q_ok = zeros(ops.Ny, ops.Nx, 5);
    q_ok(:, :, 1) = 0.03;
    q_ok(:, :, 2) = 0.01;
    [ok, info_ok] = BE2_is_qfield_admissible(q_ok, opts);
    if ~ok || ~info_ok.ok || any(~isfinite(struct_values(info_ok)))
        error('test_BE2_qfield_admissibility:AdmissibleFailed', ...
            'near-isotropic q should be admissible with finite diagnostics.');
    end

    q_bad = zeros(ops.Ny, ops.Nx, 5);
    q_bad(:, :, 1) = 1.2;
    [bad_ok, info_bad] = BE2_is_qfield_admissible(q_bad, opts);
    if bad_ok || info_bad.num_violations ~= ops.Nx * ops.Ny
        error('test_BE2_qfield_admissibility:ViolationFailed', ...
            'out-of-range q should be inadmissible at every point.');
    end

    expected_min = -0.4;
    expected_max = 0.8;
    min_error = abs(info_bad.min_lambda - expected_min);
    max_error = abs(info_bad.max_lambda - expected_max);
    assert_below(min_error, 5e-14, 'min eigenvalue');
    assert_below(max_error, 5e-14, 'max eigenvalue');

    diag = struct();
    diag.ok_min_lambda = info_ok.min_lambda;
    diag.ok_max_lambda = info_ok.max_lambda;
    diag.ok_num_violations = info_ok.num_violations;
    diag.bad_min_lambda = info_bad.min_lambda;
    diag.bad_max_lambda = info_bad.max_lambda;
    diag.bad_num_violations = info_bad.num_violations;
    diag.min_eigen_error = min_error;
    diag.max_eigen_error = max_error;
end

function values = struct_values(s)
    names = fieldnames(s);
    values = [];
    for k = 1:numel(names)
        if isnumeric(s.(names{k})) || islogical(s.(names{k}))
            values(end + 1) = double(s.(names{k})); %#ok<AGROW>
        end
    end
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_qfield_admissibility:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
