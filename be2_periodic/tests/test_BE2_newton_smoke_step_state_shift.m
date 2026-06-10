function diag = test_BE2_newton_smoke_step_state_shift()
%TEST_BE2_NEWTON_SMOKE_STEP_STATE_SHIFT State shifting and input immutability.
    [fields, ops, params, opts] = smooth_case();
    originals = {fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, fields.p_cur};
    [state_new, step_info] = BE2_step2_newton_smoke( ...
        fields.q_prev, fields.q_cur, fields.v_prev, fields.v_cur, ...
        fields.p_cur, ops, params, opts);
    [v_projected, p_projected] = BE2_project_velocity_second_order( ...
        state_new.v_tilde_new, fields.p_cur, ops, params);

    qprev_shift = norm(state_new.q_prev(:) - fields.q_cur(:), inf);
    vprev_shift = norm(state_new.v_prev(:) - fields.v_cur(:), inf);
    vcur_projected = norm(state_new.v_cur(:) - v_projected(:), inf);
    pcur_projected = norm(state_new.p_cur(:) - p_projected(:), inf);
    input_mutation = max([norm(fields.q_prev(:) - originals{1}(:), inf), ...
        norm(fields.q_cur(:) - originals{2}(:), inf), ...
        norm(fields.v_prev(:) - originals{3}(:), inf), ...
        norm(fields.v_cur(:) - originals{4}(:), inf), ...
        norm(fields.p_cur(:) - originals{5}(:), inf)]);

    assert_below(qprev_shift, 0, 'q_prev shift');
    assert_below(vprev_shift, 0, 'v_prev shift');
    assert_below(vcur_projected, 0, 'v_cur projection');
    assert_below(pcur_projected, 0, 'p_cur projection');
    assert_below(input_mutation, 0, 'input mutation');
    if ~isequal(size(state_new.q_cur), [ops.Ny, ops.Nx, 5]) || ...
            ~isequal(size(state_new.v_cur), [ops.Ny, ops.Nx, 3]) || ...
            ~isequal(size(state_new.p_cur), [ops.Ny, ops.Nx])
        error('test_BE2_newton_smoke_step_state_shift:BadShape', ...
            'shifted state has wrong shape.');
    end
    if ~step_info.step_accepted
        error('test_BE2_newton_smoke_step_state_shift:StepNotAccepted', ...
            'state shift test expected accepted step.');
    end

    diag = struct();
    diag.qprev_shift_inf = qprev_shift;
    diag.vprev_shift_inf = vprev_shift;
    diag.vcur_projection_inf = vcur_projected;
    diag.pcur_projection_inf = pcur_projected;
    diag.input_mutation_inf = input_mutation;
    diag.q_cur_norm = norm(state_new.q_cur(:), 2);
    diag.v_cur_norm = norm(state_new.v_cur(:), 2);
end

function [fields, ops, params, opts] = smooth_case()
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1.0e-5, 'rho_s', 1.1, ...
        'eta', 0.6, 'c', 0.7, 'zeta', 0.8, 'I22', 0.9, 'm0', 1.2, ...
        'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
    opts = BE2_default_options(struct('radau_nq', 3, 'epsilon_projection', 2.0e-2, ...
        'closure_diagnostics', true, 'gmres_tol', 1.0e-7, ...
        'gmres_maxit', 30, 'newton_smoke_max_iter', 6));
    fields = BE2_make_deterministic_fields(ops, params, opts, 23);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_newton_smoke_step_state_shift:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
