function [state1, startup_info] = BE2_step1_startup_newton_smoke(state0, ops, params, opts)
%BE2_STEP1_STARTUP_NEWTON_SMOKE First-step smoke startup for BE2 experiments.
%   This helper creates first-step history for second-order smoke convergence
%   experiments.  It is not a production stepper.
    if nargin < 3 || isempty(params)
        params = struct();
    end
    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_state0(state0, ops);

    [state_step, step_info] = BE2_step2_newton_smoke( ...
        state0.q_cur, state0.q_cur, state0.v_cur, state0.v_cur, ...
        state0.p_cur, ops, params, opts);

    state1 = struct();
    state1.q_prev = state0.q_cur;
    state1.q_cur = state_step.q_cur;
    state1.v_prev = state0.v_cur;
    state1.v_cur = state_step.v_cur;
    state1.p_cur = state_step.p_cur;
    state1.v_tilde_new = state_step.v_tilde_new;
    state1.t_cur = get_field(state0, 't_cur', 0.0) + params.dt;
    state1.step = get_field(state0, 'step', 0) + 1;

    startup_info = struct();
    startup_info.step_info = step_info;
    startup_info.policy = 'first_order_startup_smoke';
    startup_info.q_admissible = step_info.q_admissible;
    startup_info.q_margin = BE2_q_margin_diagnostics(state1.q_cur, opts);
    startup_info.div_after_projection = step_info.div_after_projection;
    startup_info.pressure_mean = step_info.pressure_mean;
    startup_info.residual_reduction_ratio = step_info.residual_reduction_ratio;
    startup_info.success = step_info.step_accepted && step_info.q_admissible && ...
        step_info.div_after_projection < 1.0e-6;
    startup_info.reason = step_info.reason;
end

function value = get_field(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end

function validate_state0(state0, ops)
    if ~isequal(size(state0.q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_step1_startup_newton_smoke:BadQShape', ...
            'state0.q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(state0.v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_step1_startup_newton_smoke:BadVShape', ...
            'state0.v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(state0.p_cur), [ops.Ny, ops.Nx])
        error('BE2_step1_startup_newton_smoke:BadPShape', ...
            'state0.p_cur must be Ny-by-Nx.');
    end
end
