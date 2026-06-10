function diag = test_BE2_periodic_profile_context()
%TEST_BE2_PERIODIC_PROFILE_CONTEXT Round 45 context smoke.
    off = BE2_periodic_profile_context(struct());
    on = BE2_periodic_profile_context(struct('profile_runtime', true, ...
        'profile_fine_grained', true));

    required = {'enabled', 'stage_names', 'time_by_stage', ...
        'call_count_by_stage', 'notes'};
    for k = 1:numel(required)
        if ~isfield(on, required{k})
            error('test_BE2_periodic_profile_context:MissingField', ...
                'missing prof.%s.', required{k});
        end
    end
    if off.enabled || ~on.enabled || isempty(on.stage_names)
        error('test_BE2_periodic_profile_context:BadEnabledState', ...
            'profile context enabled flags are incorrect.');
    end

    diag = struct();
    diag.default_enabled = off.enabled;
    diag.enabled = on.enabled;
    diag.stage_count = numel(on.stage_names);
end
