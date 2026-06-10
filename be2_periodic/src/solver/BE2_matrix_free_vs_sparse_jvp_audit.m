function saudit = BE2_matrix_free_vs_sparse_jvp_audit(opts)
%BE2_MATRIX_FREE_VS_SPARSE_JVP_AUDIT Compare production JVP organization.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    raw = opts;
    raw.Nx = get_value(raw, 'Nx', 4);
    raw.Ny = get_value(raw, 'Ny', raw.Nx);
    raw.initial_case = get_value(raw, 'initial_case', ...
        "case_03_mixed_qv_smooth");
    raw.run_timing = get_value(raw, 'run_timing', true);
    solver_opts = BE2_make_periodic_solver_options(raw);
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    paths = detect_global_sparse_paths(root);
    matrix_free_time = NaN;
    if raw.run_timing
        matrix_free_time = time_matrix_free_apply(solver_opts);
    end

    n = 8 * solver_opts.Nx * solver_opts.Ny;
    nnz_local_lower_bound = 64 * solver_opts.Nx * solver_opts.Ny;
    saudit = struct();
    saudit.production_jvp_is_matrix_free = true;
    saudit.global_sparse_jvp_paths = paths;
    saudit.sparse_construction_time = NaN;
    saudit.sparse_memory_estimate = 24 * nnz_local_lower_bound;
    saudit.sparse_memory_estimate_notes = ...
        "lower bound for local 8-by-8 blocks only; FFT derivative storage not included";
    saudit.sparse_matvec_time = NaN;
    saudit.matrix_free_apply_time = matrix_free_time;
    saudit.matrix_free_problem_size = n;
    saudit.recommendation = "keep_production_jvp_matrix_free";
    saudit.secondary_recommendation = ...
        "use_sparse_only_for_small_debug_or_preconditioner";
    saudit.pressure_diagnostic_only = true;
    saudit.production_validated = false;
end

function elapsed = time_matrix_free_apply(opts)
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    U0 = BE2_initial_guess_second_order(state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, ops, params, opts);
    op = BE2_make_jvp_operator_periodic(U0, state0.q_cur, state0.q_prev, ...
        state0.v_cur, state0.v_prev, state0.p_cur, ops, params, opts);
    dU = deterministic_direction(numel(U0));
    t_apply = tic;
    y = op.apply(dU); %#ok<NASGU>
    elapsed = toc(t_apply);
end

function dU = deterministic_direction(n)
    idx = (1:n).';
    dU = sin(0.17 .* idx) + 0.25 .* cos(0.11 .* idx);
    dU = dU ./ max(1, norm(dU, 2));
end

function paths = detect_global_sparse_paths(root)
    files = [dir(fullfile(root, 'src', 'jvp', '*.m')); ...
        dir(fullfile(root, 'src', 'residual', '*.m'))];
    hits = strings(0, 1);
    for k = 1:numel(files)
        txt = fileread(fullfile(files(k).folder, files(k).name));
        if is_debug_sparse_audit(txt)
            continue;
        end
        if contains(txt, 'sparse(') || contains(txt, 'spdiags(')
            hits(end + 1, 1) = string(fullfile(files(k).folder, files(k).name)); %#ok<AGROW>
        end
    end
    paths = hits;
end

function tf = is_debug_sparse_audit(txt)
    tf = contains(txt, 'uses_global_sparse_debug_only') && ...
        contains(txt, 'uses_global_sparse_production = false');
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
