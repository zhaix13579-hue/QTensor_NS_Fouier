function diag = test_BE2_initial_guess_second_order()
%TEST_BE2_INITIAL_GUESS_SECOND_ORDER Tests experimental initial guess helper.
    ops = BE2_periodic_operators(4, 4, 2*pi, 2*pi);
    params = BE2_default_params(struct('dt', 1e-5));
    opts = BE2_default_options(struct('initial_guess_theta', 0.5, ...
        'admissibility_margin', 1e-10));

    q_cur = zeros(ops.Ny, ops.Nx, 5);
    q_cur(:, :, 1) = 0.03;
    q_prev = q_cur;
    q_prev(:, :, 1) = -2.0;
    v_cur = smooth_v(ops, 0.1);
    v_prev = smooth_v(ops, 0.3);

    originals = {q_cur, q_prev, v_cur, v_prev};
    U0 = BE2_initial_guess_second_order(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
    [q_guess, v_guess] = BE2_unpack_unknown_qv(U0, ops);
    [q_ok, ~] = BE2_is_qfield_admissible(q_guess, opts);

    if numel(U0) ~= 8 * ops.Nx * ops.Ny || ~isequal(size(q_guess), [ops.Ny, ops.Nx, 5]) ...
            || ~isequal(size(v_guess), [ops.Ny, ops.Nx, 3]) || ~q_ok
        error('test_BE2_initial_guess_second_order:InvalidGuess', ...
            'initial guess has wrong shape or inadmissible q.');
    end

    mutation_error = max([norm(q_cur(:) - originals{1}(:), inf), ...
        norm(q_prev(:) - originals{2}(:), inf), ...
        norm(v_cur(:) - originals{3}(:), inf), ...
        norm(v_prev(:) - originals{4}(:), inf)]);
    assert_below(mutation_error, 0, 'input mutation');

    diag = struct();
    diag.vector_length = numel(U0);
    diag.q_guess_norm = norm(q_guess(:), 2);
    diag.v_guess_norm = norm(v_guess(:), 2);
    diag.q_admissible = q_ok;
    diag.input_mutation_inf = mutation_error;
end

function v = smooth_v(ops, phase)
    v = zeros(ops.Ny, ops.Nx, 3);
    v(:, :, 1) = 0.04 * sin(ops.X + phase);
    v(:, :, 2) = 0.03 * cos(ops.Y - phase);
    v(:, :, 3) = 0.02 * sin(ops.X - ops.Y + phase);
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_initial_guess_second_order:Failed', ...
            '%s error %.16e > %.16e', name, value, tol);
    end
end
