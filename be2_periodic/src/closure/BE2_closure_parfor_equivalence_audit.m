function audit = BE2_closure_parfor_equivalence_audit(opts)
%BE2_CLOSURE_PARFOR_EQUIVALENCE_AUDIT Compare serial and opt-in backend.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 4);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    qbar = BE2_compute_qbar(state0.q_cur, state0.q_prev, opts);

    serial_opts = opts;
    serial_opts.use_closure_parfor = false;
    serial_opts.closure_parallel_backend = "serial";
    t_serial = tic;
    [serial, serial_info] = BE2_closure_solve_from_q_parfor_prototype( ...
        qbar, serial_opts);
    serial_time = toc(t_serial);

    parallel_opts = opts;
    parallel_opts.use_closure_parfor = true;
    parallel_opts.closure_parallel_backend = string(get_value(opts, ...
        'closure_parallel_backend', "parfor"));
    t_parallel = tic;
    [parallel, parallel_info] = BE2_closure_solve_from_q_parfor_prototype( ...
        qbar, parallel_opts);
    parallel_time = toc(t_parallel);

    err = compare_closures(serial, parallel);
    primary = [err.M_l2, err.M_inv_l2, err.m4P_l2, err.B_l2, ...
        err.eigen_l2, err.q_margin_diff];
    success = all(primary(isfinite(primary)) <= 1.0e-12) && ...
        serial_info.closure_failure_count == ...
        parallel_info.closure_failure_count;

    audit = struct();
    audit.a_l2 = NaN;
    audit.M_l2 = err.M_l2;
    audit.M_inv_l2 = err.M_inv_l2;
    audit.m4P_l2 = err.m4P_l2;
    audit.Q4_l2 = NaN;
    audit.B_l2 = err.B_l2;
    audit.eigen_l2 = err.eigen_l2;
    audit.q_margin_diff = err.q_margin_diff;
    audit.serial_time = serial_time;
    audit.parallel_time = parallel_time;
    audit.speedup = serial_time ./ max(parallel_time, eps);
    audit.worker_count = parallel_info.worker_count;
    audit.parpool_startup_time = parallel_info.parpool_startup_time;
    audit.success = success;
    audit.reason = reason_from_info(success, parallel_info);
    audit.serial_failure_count = serial_info.closure_failure_count;
    audit.parallel_failure_count = parallel_info.closure_failure_count;
    audit.backend_used = parallel_info.backend_used;
    audit.default_parfor_enabled = false;
    audit.pressure_diagnostic_only = true;
    audit.production_validated = false;
end

function err = compare_closures(a, b)
    err = struct();
    err.M_l2 = rel_l2(a.M, b.M);
    err.M_inv_l2 = rel_l2(a.M_inv, b.M_inv);
    err.m4P_l2 = rel_l2(a.N, b.N);
    err.B_l2 = rel_l2(a.N, b.N);
    err.eigen_l2 = abs(get_field(a.closure_info, 'min_eig_M', NaN) - ...
        get_field(b.closure_info, 'min_eig_M', NaN));
    err.q_margin_diff = abs(get_field(a.closure_info, ...
        'min_distance_to_lower', NaN) - get_field(b.closure_info, ...
        'min_distance_to_lower', NaN));
end

function r = reason_from_info(success, info)
    if ~success
        r = "closure_parfor_not_equivalent";
    elseif string(info.reason) == "parallel_toolbox_unavailable" || ...
            string(info.reason) == "parallel_pool_unavailable"
        r = string(info.reason);
    else
        r = "closure_parfor_equivalent";
    end
end

function value = rel_l2(a, b)
    value = norm(a(:) - b(:), 2) ./ max(1, norm(a(:), 2));
end

function value = get_field(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
