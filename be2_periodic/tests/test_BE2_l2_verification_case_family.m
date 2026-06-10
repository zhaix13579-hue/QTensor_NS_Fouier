function diag = test_BE2_l2_verification_case_family()
%TEST_BE2_L2_VERIFICATION_CASE_FAMILY Round 34 case-family smoke.
    opts = struct('l2_case_Nx', 4, 'l2_case_Ny', 4);
    cases = BE2_l2_verification_case_family(opts);
    if numel(cases) < 3
        error('test_BE2_l2_verification_case_family:MissingCases', ...
            'expected at least three L2 verification cases.');
    end

    q_admissible = false(1, numel(cases));
    div_v_l2 = NaN(1, numel(cases));
    pressure_mean = NaN(1, numel(cases));
    qbar_projection_count = NaN(1, numel(cases));
    forcing_finite = false(1, numel(cases));
    q_distance_to_lower = NaN(1, numel(cases));
    for k = 1:numel(cases)
        d = cases(k).diagnostics;
        q_admissible(k) = d.q_admissible;
        div_v_l2(k) = d.div_v_l2;
        pressure_mean(k) = d.pressure_mean;
        qbar_projection_count(k) = d.qbar_projection_count;
        forcing_finite(k) = d.forcing_finite && d.no_nan_inf;
        q_distance_to_lower(k) = d.q_margin.min_distance_to_lower;
        if ~isfield(cases(k), 'name') || isempty(cases(k).name) || ...
                ~isfield(cases(k), 'q_amplitude') || ...
                ~isfield(cases(k), 'v_amplitude') || ...
                ~isfield(cases(k), 'pressure_amplitude') || ...
                ~isfield(cases(k), 'omega')
            error('test_BE2_l2_verification_case_family:BadCaseFields', ...
                'case %d is missing required metadata.', k);
        end
    end

    if ~all(q_admissible) || any(q_distance_to_lower <= 0)
        error('test_BE2_l2_verification_case_family:QNotAdmissible', ...
            'all cases must be q-admissible.');
    end
    if max(abs(div_v_l2)) > 1.0e-12
        error('test_BE2_l2_verification_case_family:VelocityNotDivergenceFree', ...
            'manufactured velocity should be divergence-free to roundoff.');
    end
    if max(abs(pressure_mean)) > 1.0e-12
        error('test_BE2_l2_verification_case_family:PressureMean', ...
            'manufactured pressure should be zero-mean.');
    end
    if any(qbar_projection_count ~= 0) || ~all(forcing_finite)
        error('test_BE2_l2_verification_case_family:BadDiagnostics', ...
            'qbar projection or nonfinite forcing detected.');
    end

    diag = struct();
    diag.case_count = numel(cases);
    diag.case_names = strjoin({cases.name}, ',');
    diag.min_q_distance_to_lower = min(q_distance_to_lower);
    diag.max_div_v_l2 = max(abs(div_v_l2));
    diag.max_abs_pressure_mean = max(abs(pressure_mean));
    diag.max_qbar_projection_count = max(qbar_projection_count);
    diag.all_forcing_finite = all(forcing_finite);
end
