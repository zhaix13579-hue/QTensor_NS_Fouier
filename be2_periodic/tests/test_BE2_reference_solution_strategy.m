function diag = test_BE2_reference_solution_strategy()
%TEST_BE2_REFERENCE_SOLUTION_STRATEGY Extra-fine reference planning.
    dt_list = [1.0e-5, 5.0e-6, 2.5e-6];
    T = 2.0e-5;
    strategy = BE2_reference_solution_strategy(dt_list, T, struct());
    if strategy.dt_ref ~= 1.25e-6 || ~strategy.reference_is_extra_fine || ...
            ~strcmp(strategy.reference_quality, 'stronger_smoke_reference')
        error('test_BE2_reference_solution_strategy:BadDefaultReference', ...
            'default strategy should use min(dt)/2 as stronger smoke reference.');
    end
    expected_steps = [2, 4, 8, 16];
    if any(strategy.step_counts ~= expected_steps)
        error('test_BE2_reference_solution_strategy:BadStepCounts', ...
            'unexpected step counts.');
    end

    weak = BE2_reference_solution_strategy(dt_list, T, ...
        struct('convergence_dt_ref', min(dt_list)));
    if weak.reference_is_extra_fine || ~strcmp(weak.reference_quality, 'weak')
        error('test_BE2_reference_solution_strategy:BadWeakReference', ...
            'reference equal to finest comparison dt should be weak.');
    end

    failed = false;
    try
        BE2_reference_solution_strategy([1.0e-5, 3.0e-6], T, struct());
    catch
        failed = true;
    end
    if ~failed
        error('test_BE2_reference_solution_strategy:BadDtAccepted', ...
            'dt values that do not divide T should fail.');
    end

    diag = struct();
    diag.dt_ref = strategy.dt_ref;
    diag.step_counts = strategy.step_counts;
    diag.reference_quality = strategy.reference_quality;
    diag.weak_reference_quality = weak.reference_quality;
    diag.bad_dt_rejected = failed;
end
