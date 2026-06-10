function b_left = b_left_vec_legendre(q_new, q_old, ops, c21, c22, c24, dt, M, m4P, Q4, rhos, eta)
    % Left-hand side vector for the Legendre collocation discretization.
    %
    % This assembles the implicit side of the first-order time discretization.
    % Q-equations use the implicit chemical potential nu_+(Q^{n+1}) through
    % the local mobility tensor M^n, while transport uses the old Q-gradient
    % and the new velocity. Velocity equations contain the implicit viscous
    % Legendre derivatives and the two Q/flow coupling terms:
    %
    %   div(N^n mu_+^{n+1}) and div(kappa^{n+1} M4^n).

    n = ops.n;
    N = n * n;
    v_l = 8 * N;
    b_left = zeros(v_l, 1);

    [index1, index2] = BE_state_indices(n);
    nu_p = nu_plus_legendre(q_new(index1), ops, c21, c22, c24);

    F_new = vec8_to_field(q_new, n);
    F_old = vec8_to_field(q_old, n);

    [Fx_new, Fy_new, Fxx_new, Fxy_new, Fyy_new] = BE_legendre_derivatives(F_new, ops);
    [Fx_old, Fy_old] = BE_legendre_derivatives(F_old(:, :, 1:5), ops);

    q_old_x = reshape(Fx_old, [], 5);
    q_old_y = reshape(Fy_old, [], 5);

    v_old = reshape(F_old(:, :, 6:8), [], 3);
    v_new = reshape(F_new(:, :, 6:8), [], 3);
    vx_new = reshape(Fx_new(:, :, 6:8), [], 3);
    vy_new = reshape(Fy_new(:, :, 6:8), [], 3);
    vxx_new = reshape(Fxx_new(:, :, 6:8), [], 3);
    vxy_new = reshape(Fxy_new(:, :, 6:8), [], 3);
    vyy_new = reshape(Fyy_new(:, :, 6:8), [], 3);

    compQ = computeKappaTNProjection_legendre(q_new, q_old, m4P, ops);
    % Pointwise action of the fourth-order mobility:
    %   (M^n nu_+)_k = M_k^n nu_{+,k}.
    % BE_block5_matvec is algebraically identical to multiplying by the
    % original 5N-by-5N block diagonal sparse matrix.
    b_left(index1) = q_new(index1) + dt * BE_block5_matvec(M, nu_p) - dt * compQ;

    b_left(1:8:end) = b_left(1:8:end) + dt * (v_new(:, 1) .* q_old_x(:, 1) + v_new(:, 2) .* q_old_y(:, 1));
    b_left(2:8:end) = b_left(2:8:end) + dt * (v_new(:, 1) .* q_old_x(:, 2) + v_new(:, 2) .* q_old_y(:, 2));
    b_left(3:8:end) = b_left(3:8:end) + dt * (v_new(:, 1) .* q_old_x(:, 3) + v_new(:, 2) .* q_old_y(:, 3));
    b_left(4:8:end) = b_left(4:8:end) + dt * (v_new(:, 1) .* q_old_x(:, 4) + v_new(:, 2) .* q_old_y(:, 4));
    b_left(5:8:end) = b_left(5:8:end) + dt * (v_new(:, 1) .* q_old_x(:, 5) + v_new(:, 2) .* q_old_y(:, 5));

    compV1 = computeDivNMuS_legendre(q_old, nu_p, m4P, ops);
    compV2 = computeDivKappaM4_legendre(q_new, q_old, Q4, ops);
    b_left(index2) = b_left(index2) + rhos * q_new(index2) - dt * (compV1 + compV2);

    b_left(6:8:end) = b_left(6:8:end) ...
        + dt * rhos * (v_old(:, 1) .* vx_new(:, 1) + v_old(:, 2) .* vy_new(:, 1)) ...
        - 2 * dt * eta * (2 * vxx_new(:, 1) + vyy_new(:, 1) + vxy_new(:, 2)) ...
        - dt * sum(q_old_x .* reshape(nu_p, 5, []).', 2);

    b_left(7:8:end) = b_left(7:8:end) ...
        + dt * rhos * (v_old(:, 1) .* vx_new(:, 2) + v_old(:, 2) .* vy_new(:, 2)) ...
        - 2 * dt * eta * (vxx_new(:, 2) + 2 * vyy_new(:, 2) + vxy_new(:, 1)) ...
        - dt * sum(q_old_y .* reshape(nu_p, 5, []).', 2);

    b_left(8:8:end) = b_left(8:8:end) ...
        + dt * rhos * (v_old(:, 1) .* vx_new(:, 3) + v_old(:, 2) .* vy_new(:, 3)) ...
        - 2 * dt * eta * (vxx_new(:, 3) + vyy_new(:, 3));
end

function F = vec8_to_field(v, n)
    % Convert interleaved nodal storage into n-by-n-by-8 fields for tensor-
    % product Legendre differentiation.
    F = zeros(n * n, 8);

    for k = 1:8
        F(:, k) = v(k:8:end);
    end

    F = reshape(F, n, n, 8);
end
