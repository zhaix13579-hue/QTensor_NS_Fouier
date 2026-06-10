function V = BE_stream_velocity_legendre(psi, ops)
%BE_STREAM_VELOCITY_LEGENDRE  Velocity from stream function: v=(psi_y,-psi_x,0).
    [psi_x, psi_y] = BE_legendre_derivatives(psi, ops);
    V = zeros([size(psi), 3]);
    V(:, :, 1) = psi_y;
    V(:, :, 2) = -psi_x;
end
