function diag = test_BE2_convergence_initial_state()
%TEST_BE2_CONVERGENCE_INITIAL_STATE Deterministic smooth initial state checks.
    [ops, params, opts] = smoke_setup();
    state0 = BE2_make_convergence_initial_state(ops, params, opts);
    required = {'q_prev', 'q_cur', 'v_prev', 'v_cur', 'p_cur', 't_cur', 'step'};
    for k = 1:numel(required)
        if ~isfield(state0, required{k})
            error('test_BE2_convergence_initial_state:MissingField', ...
                'state0 missing %s.', required{k});
        end
    end
    if ~isequal(size(state0.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state0.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state0.p_cur), [ops.Ny, ops.Nx])
        error('test_BE2_convergence_initial_state:BadShape', ...
            'state0 shapes do not match BE2 conventions.');
    end
    margin = BE2_q_margin_diagnostics(state0.q_cur, opts);
    if ~margin.is_admissible || margin.is_close_to_boundary || ...
            margin.min_distance_to_lower < 0.25
        error('test_BE2_convergence_initial_state:BadQMargin', ...
            'q initial state is not safely inside the physical bounds.');
    end
    if abs(mean(state0.p_cur(:))) > 1.0e-12
        error('test_BE2_convergence_initial_state:PressureMean', ...
            'initial pressure mean should be zero.');
    end
    if any_nonfinite_state(state0)
        error('test_BE2_convergence_initial_state:NonFinite', ...
            'initial state contains NaN/Inf.');
    end

    [dqdx, ~, ~] = BE2_periodic_derivatives(state0.q_cur, ops);
    divv = BE2_periodic_divergence(state0.v_cur, ops);
    if any(~isfinite(dqdx(:))) || any(~isfinite(divv(:)))
        error('test_BE2_convergence_initial_state:BadDerivative', ...
            'periodic derivatives produced NaN/Inf.');
    end

    diag = struct();
    diag.q_min_lambda = margin.min_lambda;
    diag.q_max_lambda = margin.max_lambda;
    diag.q_distance_to_lower = margin.min_distance_to_lower;
    diag.q_distance_to_upper = margin.min_distance_to_upper;
    diag.pressure_mean = mean(state0.p_cur(:));
    diag.derivative_norm = norm(dqdx(:), 2);
    diag.divergence_norm = norm(divv(:), 2);
end

function [ops, params, opts] = smoke_setup()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5));
    opts = BE2_default_options(struct('radau_nq', 3, ...
        'epsilon_projection', 2.0e-2, 'q_boundary_warning_margin', 1.0e-3));
end

function tf = any_nonfinite_state(s)
    tf = any(~isfinite(s.q_prev(:))) || any(~isfinite(s.q_cur(:))) || ...
        any(~isfinite(s.v_prev(:))) || any(~isfinite(s.v_cur(:))) || ...
        any(~isfinite(s.p_cur(:)));
end
