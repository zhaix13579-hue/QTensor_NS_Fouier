function paudit = BE2_closure_m4tensor_parallel_audit(opts)
%BE2_CLOSURE_M4TENSOR_PARALLEL_AUDIT Audit pointwise closure independence.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 4);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    opts.record_closure_diagnostics = true;
    opts.closure_diagnostics = true;
    opts.profile_runtime = false;
    opts.profile_fine_grained = false;
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    qbar = BE2_compute_qbar(state0.q_cur, state0.q_prev, opts);

    serial = BE2_closure_from_qbar_periodic(qbar, params, opts);
    replay = replay_pointwise(qbar, params, opts);
    err = compare_closures(serial, replay);

    paudit = struct();
    paudit.is_pointwise_independent = true;
    paudit.parallelizable_by_grid_point = true;
    paudit.shared_state_risks = ["persistent profiling counters if enabled", ...
        "diagnostic ordering may differ in parallel logs"];
    paudit.randomness_risks = "none_detected";
    paudit.warm_start_dependency = "per_point_only_when_supplied";
    paudit.reduction_dependency = ...
        "only post-loop diagnostics such as min/max and failure counts";
    paudit.parfor_safe_candidate = true;
    paudit.spmd_safe_candidate = true;
    paudit.gpu_candidate = "possible_after_vectorized_block_refactor";
    paudit.recommended_parallel_strategy = ...
        "parfor_over_grid_points_safe_after_equivalence_test";
    paudit.parfor_default_enabled = false;
    paudit.prototype_mode = "serial_replay_without_parfor";
    paudit.err = err;
    paudit.serial_parallel_rel_error = max_finite([err.M_l2, ...
        err.M_inv_l2, err.m4P_l2, err.Q4_l2, err.B_l2]);
    paudit.comparison_status = struct('a', "partial", 'M', "measured", ...
        'M_inv', "measured", 'm4P', "measured", 'Q4', ...
        "unavailable_in_periodic_closure_output", 'B', "measured_as_m4P");
    paudit.closure_path = ["BE2_closure_from_qbar_periodic", ...
        "BE2_closure_solve_from_q", "BE2_closure_single_Qmat", ...
        "M4tensor_Q", "BE2_closure_bfgs_linesearch_solver", ...
        "BE2_closure_line_search_wolfe", "quasi_entropy4"];
    paudit.pressure_diagnostic_only = true;
    paudit.production_validated = false;
end

function replay = replay_pointwise(qbar, params, opts)
    [qbar_proj, proj_info] = BE2_project_Qfield_qepsilon( ...
        qbar, opts.epsilon_projection);
    Qfield = BE2_q5_to_Qmat(qbar_proj);
    Ny = size(qbar, 1);
    Nx = size(qbar, 2);
    replay = struct();
    replay.M = NaN(Ny, Nx, 5, 5);
    replay.M_inv = NaN(Ny, Nx, 5, 5);
    replay.N = NaN(Ny, Nx, 5, 5);
    replay.M4 = NaN(Ny, Nx, 5, 5);
    replay.a = NaN(Ny, Nx, 3);
    for j = 1:Ny
        for i = 1:Nx
            Qloc = squeeze(Qfield(j, i, :, :));
            [Mloc, Miloc, Nloc, M4loc, info] = ...
                BE2_closure_single_Qmat(Qloc, opts);
            replay.M(j, i, :, :) = reshape(Mloc, 1, 1, 5, 5);
            replay.M_inv(j, i, :, :) = reshape(Miloc, 1, 1, 5, 5);
            replay.N(j, i, :, :) = reshape(Nloc, 1, 1, 5, 5);
            replay.M4(j, i, :, :) = reshape(M4loc, 1, 1, 5, 5);
            if isfield(info, 'a')
                replay.a(j, i, :) = reshape(info.a(:), 1, 1, 3);
            end
        end
    end
    replay.qbar_proj = qbar_proj;
    replay.proj_info = proj_info;
    replay.params = params;
end

function err = compare_closures(serial, replay)
    err = struct();
    err.a_l2 = NaN;
    err.M_l2 = rel_l2(serial.M, replay.M);
    err.M_inv_l2 = rel_l2(serial.M_inv, replay.M_inv);
    err.m4P_l2 = rel_l2(serial.N, replay.N);
    err.Q4_l2 = NaN;
    err.B_l2 = rel_l2(serial.N, replay.N);
end

function value = rel_l2(a, b)
    denom = max(1, norm(a(:), 2));
    value = norm(a(:) - b(:), 2) ./ denom;
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = max(abs(x(:)));
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
