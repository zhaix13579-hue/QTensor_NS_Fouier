function diag = test_BE2_diagnostic_sampling_policy()
%TEST_BE2_DIAGNOSTIC_SAMPLING_POLICY Round 47 diagnostic sampling policy.
    policy = BE2_diagnostic_sampling_policy(struct( ...
        'diagnostic_sampling_stride', 3));
    if policy.stride ~= 3 || ~policy.affects_saved_output_only || ...
            ~policy.safety_checks_every_step || ...
            ~policy.failure_detection_every_step
        error('test_BE2_diagnostic_sampling_policy:Failed', ...
            'diagnostic sampling policy skipped safety requirements.');
    end

    diag = struct();
    diag.stride = policy.stride;
    diag.sample_every_step = policy.sample_every_step;
    diag.safety_checks_every_step = policy.safety_checks_every_step;
    diag.affects_saved_output_only = policy.affects_saved_output_only;
end
