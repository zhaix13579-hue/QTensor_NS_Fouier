function b_fun = b_right_vec_legendre(q_old, p, ops, M, c02, c24, dt, m4P, rhos)
    % Right-hand side vector for the Legendre collocation discretization.
    %
    % This contains all explicitly treated data from time level n: Q^n,
    % pressure gradient p^n, nu_-(Q^n), and the explicit coupling
    % div(N^n nu_-^n). Spatial derivatives are Legendre collocation
    % derivatives, not finite differences.

    n = ops.n;
    N = n * n;
    v_l = 8 * N;
    b_fun = zeros(v_l, 1);

    F = zeros(n, n, 5);

    for comp = 1:5
        F(:, :, comp) = reshape(q_old(comp:8:v_l), n, n);
    end

    [Fx, Fy] = BE_legendre_derivatives(F, ops);
    q_x = reshape(Fx, [], 5);
    q_y = reshape(Fy, [], 5);
    q_flat = reshape(F, [], 5);

    p_mat = reshape(p, n, n);
    [p_x_mat, p_y_mat] = BE_legendre_derivatives(p_mat, ops);
    p_x = p_x_mat(:);
    p_y = p_y_mat(:);

    nu_min = nu_minus_legendre(q_old, ops, c02, c24);
    % Apply the old-time local mobility tensor without assembling a large
    % sparse block diagonal matrix.
    num = dt * BE_block5_matvec(M, nu_min);

    b_fun(1:8:end) = q_flat(:, 1) + num(1:5:end);
    b_fun(2:8:end) = q_flat(:, 2) + num(2:5:end);
    b_fun(3:8:end) = q_flat(:, 3) + num(3:5:end);
    b_fun(4:8:end) = q_flat(:, 4) + num(4:5:end);
    b_fun(5:8:end) = q_flat(:, 5) + num(5:5:end);

    DivNMuS = computeDivNMuS_legendre(q_old, nu_min, m4P, ops);

    b_fun(6:8:end) = rhos * q_old(6:8:end) - dt * p_x - dt * DivNMuS(1:3:end) ...
        - dt * sum(q_x .* reshape(nu_min, 5, []).', 2);
    b_fun(7:8:end) = rhos * q_old(7:8:end) - dt * p_y - dt * DivNMuS(2:3:end) ...
        - dt * sum(q_y .* reshape(nu_min, 5, []).', 2);
    b_fun(8:8:end) = rhos * q_old(8:8:end) - dt * DivNMuS(3:3:end);
end
