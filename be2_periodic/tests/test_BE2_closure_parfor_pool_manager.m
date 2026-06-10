function diag = test_BE2_closure_parfor_pool_manager()
%TEST_BE2_CLOSURE_PARFOR_POOL_MANAGER Round 51 pool policy smoke.
    defaults = BE2_default_options();
    [p0, started0] = BE2_closure_parfor_pool_manager(defaults);
    if p0.available || started0 || p0.reason ~= "serial_backend_requested"
        error('test_BE2_closure_parfor_pool_manager:DefaultStarted', ...
            'default pool policy must not start or require a pool.');
    end

    opts = defaults;
    opts.use_closure_parfor = true;
    opts.closure_parallel_backend = "parfor";
    opts.closure_parfor_num_workers = 2;
    opts.closure_parfor_start_pool_if_missing = false;
    [p1, started1] = BE2_closure_parfor_pool_manager(opts);
    legal = ["parallel_pool_available", ...
        "parallel_pool_available_worker_count_mismatch", ...
        "parallel_pool_unavailable", "parallel_toolbox_unavailable"];
    if started1 || ~any(p1.reason == legal)
        error('test_BE2_closure_parfor_pool_manager:BadReason', ...
            'parfor-requested no-start policy returned illegal reason.');
    end

    diag = struct('default_available', p0.available, ...
        'parfor_reason', p1.reason, 'started_pool', started1);
end
