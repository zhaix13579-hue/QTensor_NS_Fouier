function [closure, info] = BE2_closure_solve_from_q_parfor_strict(q, opts)
%BE2_CLOSURE_SOLVE_FROM_Q_PARFOR_STRICT Strict opt-in closure parfor path.
%   Each grid point calls the existing single-point closure stack:
%   BE2_closure_single_Qmat -> M4tensor_Q -> BFGS + Wolfe LineSearch.
    t_total = tic;
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_q(q);

    [qbar_proj, proj_info] = BE2_project_Qfield_qepsilon( ...
        q, opts.epsilon_projection);
    Qfield = BE2_q5_to_Qmat(qbar_proj);
    Ny = size(q, 1);
    Nx = size(q, 2);
    Npts = Nx * Ny;

    [pool_info, started_pool] = BE2_closure_parfor_pool_manager(opts);
    use_parallel = opts.use_closure_parfor && ...
        string(opts.closure_parallel_backend) == "parfor" && ...
        pool_info.available;

    if use_parallel
        [raw, loop_time] = run_parallel(Qfield, opts, Npts);
        reason = "parfor_backend_completed";
        backend_used = "parfor";
    else
        [raw, loop_time] = run_serial(Qfield, opts, Npts);
        if opts.use_closure_parfor && string(opts.closure_parallel_backend) == "parfor"
            reason = pool_info.reason;
        else
            reason = "serial_backend_completed";
        end
        backend_used = "serial";
    end

    [closure, info] = package_closure(raw, qbar_proj, proj_info, Nx, Ny, opts);
    info.backend_requested = string(opts.closure_parallel_backend);
    info.backend_used = backend_used;
    info.reason = reason;
    info.worker_count = pool_info.worker_count;
    info.requested_worker_count = pool_info.requested_worker_count;
    info.parallel_pool_available = pool_info.available;
    info.pool_started_by_call = started_pool;
    info.parpool_startup_time = pool_info.pool_startup_time;
    info.point_loop_time = loop_time;
    info.total_time = toc(t_total);
    info.parallel_time_excluding_pool_startup = loop_time;
    info.parallel_time_including_pool_startup = loop_time + ...
        pool_info.pool_startup_time;
    info.strict_parfor = true;
    info.no_cross_point_warm_start = true;
    info.no_mutable_shared_state = true;
end

function [raw, loop_time] = run_serial(Qfield, opts, Npts)
    raw = empty_raw(Npts);
    t_loop = tic;
    for idx = 1:Npts
        raw(idx) = solve_one(Qfield, idx, opts);
    end
    loop_time = toc(t_loop);
end

function [raw, loop_time] = run_parallel(Qfield, opts, Npts)
    raw = empty_raw(Npts);
    t_loop = tic;
    parfor idx = 1:Npts
        raw(idx) = solve_one(Qfield, idx, opts);
    end
    loop_time = toc(t_loop);
end

function out = solve_one(Qfield, idx, opts)
    [Ny, Nx, ~, ~] = size(Qfield);
    [j, i] = ind2sub([Ny, Nx], idx);
    Qloc = squeeze(Qfield(j, i, :, :));
    out = empty_raw(1);
    try
        [Mloc, Miloc, Nloc, M4loc, point_info] = ...
            BE2_closure_single_Qmat(Qloc, opts);
        [V, D] = eig(0.5 * (Qloc + Qloc.'));
        [lambda, order] = sort(diag(D), 'descend');
        V = V(:, order);
        out.M = Mloc;
        out.M_inv = Miloc;
        out.N = Nloc;
        out.M4 = M4loc;
        out.m4P = Nloc;
        out.B = Nloc;
        out.Q4 = M4loc;
        out.lambda = lambda(:);
        out.a = point_info.a(:);
        out.eigenvectors = V;
        out.bfgs_iterations = point_iterations(point_info);
        out.final_grad_norm = point_grad_norm(point_info);
        out.min_eig_M = point_info.min_eig_M;
        out.min_eig_M_inv = point_info.min_eig_M_inv;
        out.cond_M = point_info.cond_M;
        out.failed = false;
        out.failure_message = "";
        out.point_info = point_info;
    catch err
        out.failed = true;
        out.failure_message = string(err.message);
        out.point_info = struct('distance_to_lower', NaN, ...
            'distance_to_upper', NaN);
    end
end

function raw = empty_raw(n)
    raw = repmat(struct('M', NaN(5, 5), 'M_inv', NaN(5, 5), ...
        'N', NaN(5, 5), 'M4', NaN(5, 5), 'm4P', NaN(5, 5), ...
        'B', NaN(5, 5), 'Q4', NaN(5, 5), 'lambda', NaN(3, 1), ...
        'a', NaN(3, 1), 'eigenvectors', NaN(3, 3), ...
        'bfgs_iterations', NaN, 'final_grad_norm', NaN, ...
        'min_eig_M', NaN, 'min_eig_M_inv', NaN, 'cond_M', NaN, ...
        'failed', true, 'failure_message', "", ...
        'point_info', struct()), n, 1);
end

function [closure, info] = package_closure(raw, qbar_proj, proj_info, Nx, Ny, opts)
    Npts = Nx * Ny;
    M_blocks = NaN(Ny, Nx, 5, 5);
    M_inv_blocks = NaN(Ny, Nx, 5, 5);
    N_blocks = NaN(Ny, Nx, 5, 5);
    M4_blocks = NaN(Ny, Nx, 5, 5);
    Q4_blocks = NaN(Ny, Nx, 5, 5);
    lambda_values = NaN(Ny, Nx, 3);
    a_values = NaN(Ny, Nx, 3);
    min_eig_M_vals = NaN(Npts, 1);
    min_eig_M_inv_vals = NaN(Npts, 1);
    cond_M_vals = NaN(Npts, 1);
    bfgs_iters = NaN(Npts, 1);
    grad_norms = NaN(Npts, 1);
    failed = false(Npts, 1);
    failure_messages = strings(Npts, 1);
    point_infos = cell(Npts, 1);

    for idx = 1:Npts
        [j, i] = ind2sub([Ny, Nx], idx);
        M_blocks(j, i, :, :) = reshape(raw(idx).M, 1, 1, 5, 5);
        M_inv_blocks(j, i, :, :) = reshape(raw(idx).M_inv, 1, 1, 5, 5);
        N_blocks(j, i, :, :) = reshape(raw(idx).N, 1, 1, 5, 5);
        M4_blocks(j, i, :, :) = reshape(raw(idx).M4, 1, 1, 5, 5);
        Q4_blocks(j, i, :, :) = reshape(raw(idx).Q4, 1, 1, 5, 5);
        lambda_values(j, i, :) = reshape(raw(idx).lambda, 1, 1, 3);
        a_values(j, i, :) = reshape(raw(idx).a, 1, 1, 3);
        min_eig_M_vals(idx) = raw(idx).min_eig_M;
        min_eig_M_inv_vals(idx) = raw(idx).min_eig_M_inv;
        cond_M_vals(idx) = raw(idx).cond_M;
        bfgs_iters(idx) = raw(idx).bfgs_iterations;
        grad_norms(idx) = raw(idx).final_grad_norm;
        failed(idx) = raw(idx).failed;
        failure_messages(idx) = raw(idx).failure_message;
        point_infos{idx} = raw(idx).point_info;
    end

    num_failed = sum(failed);
    if num_failed > 0 && opts.closure_fail_on_error
        first = find(failed, 1, 'first');
        error('BE2_closure_solve_from_q_parfor_strict:ClosureFailed', ...
            'closure failed at %d/%d points; first failure: %s', ...
            num_failed, Npts, failure_messages(first));
    end

    bfgs_diag = BE2_closure_diagnostics(point_infos);
    info = struct();
    info.num_points = Npts;
    info.num_failed = num_failed;
    info.max_projection_correction = proj_info.max_correction_inf;
    info.projection_count = proj_info.projection_count;
    info.region_counts = proj_info.region_counts;
    info.min_eig_M = min_or_nan(min_eig_M_vals(isfinite(min_eig_M_vals)));
    info.min_eig_M_inv = min_or_nan(min_eig_M_inv_vals(isfinite(min_eig_M_inv_vals)));
    info.max_cond_M = max_or_nan(cond_M_vals(isfinite(cond_M_vals)));
    info.failed = failed;
    info.failure_messages = failure_messages;
    info.max_closure_iter = bfgs_diag.max_closure_iter;
    info.max_closure_grad_norm = bfgs_diag.max_closure_grad_norm;
    info.closure_failure_count = bfgs_diag.closure_failure_count;
    info.closure_reset_count = bfgs_diag.closure_reset_count;
    info.closure_line_search_failure_count = ...
        bfgs_diag.closure_line_search_failure_count;
    info.closure_invalid_direction_count = ...
        bfgs_diag.closure_invalid_direction_count;
    info.min_distance_to_lower = bfgs_diag.min_distance_to_lower;
    info.min_distance_to_upper = bfgs_diag.min_distance_to_upper;
    info.max_point_bfgs_iterations = max_or_nan(bfgs_iters(isfinite(bfgs_iters)));
    info.max_point_grad_norm = max_or_nan(grad_norms(isfinite(grad_norms)));
    if opts.closure_diagnostics
        info.lambda_values = lambda_values;
        info.a_values = a_values;
        info.min_eig_M_values = reshape(min_eig_M_vals, Ny, Nx);
        info.min_eig_M_inv_values = reshape(min_eig_M_inv_vals, Ny, Nx);
        info.cond_M_values = reshape(cond_M_vals, Ny, Nx);
        info.point_infos = reshape(point_infos, Ny, Nx);
    end

    closure = struct();
    closure.M = M_blocks;
    closure.M_inv = M_inv_blocks;
    closure.N = N_blocks;
    closure.M4 = M4_blocks;
    closure.m4P = N_blocks;
    closure.B = N_blocks;
    closure.Q4 = Q4_blocks;
    closure.lambda = lambda_values;
    closure.a = a_values;
    closure.qbar_proj = qbar_proj;
    closure.proj_info = proj_info;
    closure.closure_info = info;
end

function value = point_iterations(point_info)
    value = NaN;
    if isfield(point_info, 'bfgs') && isfield(point_info.bfgs, 'iter')
        value = point_info.bfgs.iter;
    end
end

function value = point_grad_norm(point_info)
    value = NaN;
    if isfield(point_info, 'bfgs') && isfield(point_info.bfgs, 'grad_norm_final')
        value = point_info.bfgs.grad_norm_final;
    end
end

function value = min_or_nan(x)
    if isempty(x)
        value = NaN;
    else
        value = min(x(:));
    end
end

function value = max_or_nan(x)
    if isempty(x)
        value = NaN;
    else
        value = max(x(:));
    end
end

function validate_q(q)
    if ndims(q) ~= 3 || size(q, 3) ~= 5
        error('BE2_closure_solve_from_q_parfor_strict:InvalidQ', ...
            'q must be Ny-by-Nx-by-5.');
    end
end
