function diag = test_BE2_project_Qfield_qepsilon()
%TEST_BE2_PROJECT_QFIELD_QEPSILON Verify pointwise Q field projection.
    epsilon = 1.0e-2;
    c = BE2_qepsilon_constants(epsilon);
    Ny = 2;
    Nx = 4;
    qfield = zeros(Ny, Nx, 5);

    lambda_cases = [
        0.10,  0.00, -0.10;
        0.80, -0.30, -0.50;
        0.70, -0.10, -0.60;
        0.50,  0.20, -0.70;
        0.20,  0.10, -0.30;
       -0.05, -0.20,  0.25;
        0.90, -0.40, -0.50;
        0.12, -0.04, -0.08];

    R = rotation_matrix();
    for k = 1:(Ny*Nx)
        Q = R * builtin('diag', lambda_cases(k, :)) * R.';
        [j, i] = ind2sub([Ny, Nx], k);
        qfield(j, i, :) = BE2_Qmat_to_q5(Q);
    end

    [qproj, info] = BE2_project_Qfield_qepsilon(qfield, epsilon);
    Qproj = BE2_q5_to_Qmat(qproj);

    max_symmetry = 0;
    max_trace = 0;
    max_lower_error = 0;
    max_upper_error = 0;
    expected_projected = 0;
    expected_region_counts = zeros(1, 7);

    for k = 1:(Ny*Nx)
        [j, i] = ind2sub([Ny, Nx], k);
        Q0 = squeeze(BE2_q5_to_Qmat(squeeze(qfield(j, i, :))));
        [~, local_info] = BE2_project_Qmat_qepsilon(Q0, epsilon);
        expected_projected = expected_projected + local_info.projected;
        expected_region_counts(local_info.region_id) = expected_region_counts(local_info.region_id) + 1;

        Qloc = squeeze(Qproj(j, i, :, :));
        eigvals = eig(0.5 * (Qloc + Qloc.'));
        max_symmetry = max(max_symmetry, norm(Qloc - Qloc.', inf));
        max_trace = max(max_trace, abs(trace(Qloc)));
        max_lower_error = max(max_lower_error, max(c.L - eigvals));
        max_upper_error = max(max_upper_error, max(eigvals - c.U));
    end

    if max_symmetry > 5e-14 || max_trace > 5e-14 || ...
            max_lower_error > 5e-13 || max_upper_error > 5e-13
        error('test_BE2_project_Qfield_qepsilon:Failed', ...
            'Qfield invalid: sym %.3e trace %.3e lower %.3e upper %.3e', ...
            max_symmetry, max_trace, max_lower_error, max_upper_error);
    end
    if info.projection_count ~= expected_projected
        error('test_BE2_project_Qfield_qepsilon:Failed', ...
            'projection_count %d expected %d', info.projection_count, expected_projected);
    end
    if any(info.region_counts ~= expected_region_counts)
        error('test_BE2_project_Qfield_qepsilon:Failed', ...
            'region_counts %s expected %s', mat2str(info.region_counts), mat2str(expected_region_counts));
    end
    if info.max_correction_inf <= 0
        error('test_BE2_project_Qfield_qepsilon:Failed', 'expected a nonzero projection correction');
    end

    diag = struct();
    diag.projection_count = info.projection_count;
    diag.region_counts = info.region_counts;
    diag.max_correction_inf = info.max_correction_inf;
    diag.mean_correction_inf = info.mean_correction_inf;
    diag.max_symmetry_inf = max_symmetry;
    diag.max_trace_abs = max_trace;
    diag.max_lower_bound_error = max_lower_error;
    diag.max_upper_bound_error = max_upper_error;
end

function R = rotation_matrix()
    theta = 0.37;
    c = cos(theta);
    s = sin(theta);
    R = [c, -s, 0; s, c, 0; 0, 0, 1];
end
