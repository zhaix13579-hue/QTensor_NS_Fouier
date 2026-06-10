function [pool_info, started_pool] = BE2_closure_parfor_pool_manager(opts)
%BE2_CLOSURE_PARFOR_POOL_MANAGER Explicit closure parfor pool policy.
%   Default behavior never starts a pool. Formal benchmarks may opt in with
%   closure_parfor_start_pool_if_missing=true.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);

    pool_info = struct();
    pool_info.backend_requested = string(opts.closure_parallel_backend);
    pool_info.use_closure_parfor = logical(opts.use_closure_parfor);
    pool_info.available = false;
    pool_info.reason = "serial_backend_requested";
    pool_info.worker_count = 0;
    pool_info.requested_worker_count = requested_workers(opts);
    pool_info.started_pool = false;
    pool_info.pool_startup_time = 0;
    pool_info.include_pool_startup_time = ...
        logical(opts.closure_parfor_include_pool_startup_time);
    started_pool = false;

    if ~pool_info.use_closure_parfor || pool_info.backend_requested ~= "parfor"
        return;
    end

    pool_info.reason = "parallel_toolbox_unavailable";
    if exist('parpool', 'file') ~= 2 || exist('gcp', 'file') ~= 2
        return;
    end
    if exist('license', 'builtin') == 5 && ...
            ~license('test', 'Distrib_Computing_Toolbox')
        return;
    end

    pool = gcp('nocreate');
    if isempty(pool)
        if ~opts.closure_parfor_start_pool_if_missing
            pool_info.reason = "parallel_pool_unavailable";
            return;
        end
        try
            t_pool = tic;
            if isempty(pool_info.requested_worker_count)
                pool = parpool('local');
            else
                pool = parpool('local', pool_info.requested_worker_count);
            end
            pool_info.pool_startup_time = toc(t_pool);
            pool_info.started_pool = true;
            started_pool = true;
        catch err
            pool_info.reason = "parallel_pool_unavailable";
            pool_info.failure_message = string(err.message);
            return;
        end
    end

    pool_info.available = true;
    pool_info.reason = "parallel_pool_available";
    pool_info.worker_count = pool.NumWorkers;
    if ~isempty(pool_info.requested_worker_count) && ...
            pool.NumWorkers ~= pool_info.requested_worker_count
        pool_info.reason = "parallel_pool_available_worker_count_mismatch";
    end
end

function workers = requested_workers(opts)
    workers = opts.closure_parfor_num_workers;
    if isempty(workers)
        workers = [];
    else
        workers = double(workers);
    end
end
