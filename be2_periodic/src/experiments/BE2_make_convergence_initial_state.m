function state0 = BE2_make_convergence_initial_state(ops, params, opts)
%BE2_MAKE_CONVERGENCE_INITIAL_STATE Deterministic smooth periodic smoke state.
    if nargin < 2 || isempty(params)
        params = struct();
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params); %#ok<NASGU>
    opts = BE2_default_options(opts);

    fields = BE2_make_deterministic_fields(ops, params, opts, 37);
    q0 = fields.q_cur;
    v0 = fields.v_cur;
    p0 = fields.p_cur - mean(fields.p_cur(:));

    margin = BE2_q_margin_diagnostics(q0, opts);
    if ~margin.is_admissible || margin.is_close_to_boundary
        error('BE2_make_convergence_initial_state:BadQMargin', ...
            'deterministic convergence q state is not safely admissible.');
    end

    state0 = struct();
    state0.q_prev = q0;
    state0.q_cur = q0;
    state0.v_prev = v0;
    state0.v_cur = v0;
    state0.p_cur = p0;
    state0.t_cur = 0.0;
    state0.step = 0;
end
