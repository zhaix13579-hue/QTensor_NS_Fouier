function diag = test_BE2_periodic_runtime_timer()
%TEST_BE2_PERIODIC_RUNTIME_TIMER Round 44 passive timer smoke.
    state = struct('a', rand(2), 'b', "unchanged");
    state_before = state;
    timer = BE2_periodic_runtime_timer(struct('profile_runtime', true));
    timer = BE2_periodic_runtime_timer(timer, 'start', 'startup_total');
    pause(0.001);
    timer = BE2_periodic_runtime_timer(timer, 'stop', 'startup_total');
    timer = BE2_periodic_runtime_timer(timer, 'add', 'gmres_total', 0.01);
    timer = BE2_periodic_runtime_timer(timer, 'finalize');
    required = {'startup_total', 'closure_total', ...
        'closure_pointwise_total', 'residual_assembly_total', ...
        'jvp_setup_total', 'gmres_total', 'newton_total', ...
        'projection_total', 'diagnostics_total', 'export_total', ...
        'step_total', 'inner_solver_total', 'run_total'};
    for k = 1:numel(required)
        if ~isfield(timer.elapsed, required{k}) || ...
                timer.elapsed.(required{k}) < 0
            error('test_BE2_periodic_runtime_timer:MissingStage', ...
                'bad stage %s.', required{k});
        end
    end
    if ~isequaln(state, state_before)
        error('test_BE2_periodic_runtime_timer:StateMutation', ...
            'timer mutated external state.');
    end
    diag = struct();
    diag.startup_total = timer.elapsed.startup_total;
    diag.gmres_total = timer.elapsed.gmres_total;
    diag.stage_count = numel(required);
    diag.state_unchanged = isequaln(state, state_before);
end
