%DEMO_BE2_PICARD_SMOKE_STEP Experimental one-step Picard smoke demo.
% Run from be2_periodic after startup_be2.

ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.2, ...
    'eta', 0.8, 'c', 0.7, 'zeta', 1.0, 'I22', 0.9, 'm0', 1.3, ...
    'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2e-2, ...
    'closure_diagnostics', true, 'picard_max_iter', 8, ...
    'picard_omega_q', 0.05, 'picard_omega_v', 0.05));

fields = BE2_make_deterministic_fields(ops, params, opts, 23);
[state_new, step_info] = BE2_step2_picard_smoke( ...
    fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, fields.p_cur, ...
    ops, params, opts);

fprintf('initial residual: %.6e\n', step_info.solve_info.initial_residual_norm);
fprintf('final residual:   %.6e\n', step_info.solve_info.final_residual_norm);
fprintf('div before proj:  %.6e\n', step_info.div_before_projection);
fprintf('div after proj:   %.6e\n', step_info.div_after_projection);
fprintf('q admissible:     %d\n', step_info.q_admissible);
