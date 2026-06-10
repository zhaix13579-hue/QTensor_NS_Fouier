function E = compute_total_energy_from_state_legendre(qv, ops, c02, c21, c22, c24, rhos)
%COMPUTE_TOTAL_ENERGY_FROM_STATE_LEGENDRE  Total energy wrapper for a state vector.
    [qv_x, qv_y] = state_first_derivatives_legendre(qv, ops);
    E = TotalEnergy_legendre(qv, qv_x, qv_y, ops, c02, c21, c22, c24, rhos);
end

function [qv_x, qv_y] = state_first_derivatives_legendre(qv, ops)
    n = ops.n;
    F = zeros(n, n, 8);

    for comp = 1:8
        F(:, :, comp) = reshape(qv(comp:8:end), n, n);
    end

    [Fx, Fy] = BE_legendre_derivatives(F, ops);

    qv_x = zeros(size(qv));
    qv_y = zeros(size(qv));
    Fxv = reshape(Fx, [], 8);
    Fyv = reshape(Fy, [], 8);

    for comp = 1:8
        qv_x(comp:8:end) = Fxv(:, comp);
        qv_y(comp:8:end) = Fyv(:, comp);
    end
end
