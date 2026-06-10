function state0 = BE2_make_full_forced_exact_history(t0, dt, ops, params, opts)
%BE2_MAKE_FULL_FORCED_EXACT_HISTORY Exact manufactured history for full forced smoke.
    if nargin < 4 || isempty(params)
        params = struct();
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    params.dt = dt;
    opts = BE2_default_options(opts);

    ex_prev = BE2_manufactured_qv_solution(t0 - dt, ops, params, opts);
    ex_cur = BE2_manufactured_qv_solution(t0, ops, params, opts);
    closure_prev = BE2_closure_from_qbar_periodic(ex_prev.q, params, opts);
    closure_cur = BE2_closure_from_qbar_periodic(ex_cur.q, params, opts);

    state0 = struct();
    state0.q_prev = ex_prev.q;
    state0.q_cur = ex_cur.q;
    state0.v_prev = ex_prev.v;
    state0.v_cur = ex_cur.v;
    state0.p_cur = ex_cur.p;
    state0.t_cur = t0;
    state0.step = 0;
    state0.startup_mode = 'exact_history';
    state0.experiment_only = true;
    state0.history_info = struct();
    state0.history_info.q_prev_admissible = ex_prev.q_margin.is_admissible;
    state0.history_info.q_cur_admissible = ex_cur.q_margin.is_admissible;
    state0.history_info.q_prev_margin = ex_prev.q_margin;
    state0.history_info.q_cur_margin = ex_cur.q_margin;
    state0.history_info.qbar_projection_count_prev = closure_prev.proj_info.projection_count;
    state0.history_info.qbar_projection_count_cur = closure_cur.proj_info.projection_count;
    state0.history_info.max_qbar_projection_count = max( ...
        closure_prev.proj_info.projection_count, closure_cur.proj_info.projection_count);
    state0.history_info.div_v_prev_l2 = ex_prev.div_v_l2;
    state0.history_info.div_v_cur_l2 = ex_cur.div_v_l2;
    state0.history_info.pressure_mean_prev = ex_prev.pressure_mean;
    state0.history_info.pressure_mean_cur = ex_cur.pressure_mean;

    validate_history(state0, ops);
end

function validate_history(state0, ops)
    if ~isequal(size(state0.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state0.q_prev), [ops.Ny, ops.Nx, 5])
        error('BE2_make_full_forced_exact_history:BadQShape', ...
            'q history must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state0.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state0.v_prev), [ops.Ny, ops.Nx, 3])
        error('BE2_make_full_forced_exact_history:BadVShape', ...
            'v history must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(state0.p_cur), [ops.Ny, ops.Nx])
        error('BE2_make_full_forced_exact_history:BadPressureShape', ...
            'p_cur must be Ny-by-Nx.');
    end
    values = [state0.q_prev(:); state0.q_cur(:); state0.v_prev(:); ...
        state0.v_cur(:); state0.p_cur(:)];
    if any(~isfinite(values))
        error('BE2_make_full_forced_exact_history:NonfiniteHistory', ...
            'exact manufactured history contains nonfinite values.');
    end
end
