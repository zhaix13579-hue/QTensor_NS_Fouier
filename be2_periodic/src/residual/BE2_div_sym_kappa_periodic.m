function div_sym = BE2_div_sym_kappa_periodic(v, ops)
%BE2_DIV_SYM_KAPPA_PERIODIC Compute div(kappa(v)+kappa(v)^T).
%   With kappa_{i1}=dx(v_i), kappa_{i2}=dy(v_i), kappa_{i3}=0:
%     div_1 = dx(2*dx(v1)) + dy(dy(v1)+dx(v2))
%     div_2 = dx(dy(v1)+dx(v2)) + dy(2*dy(v2))
%     div_3 = lap(v3)
    if ndims(v) ~= 3 || ~isequal(size(v), [ops.Ny, ops.Nx, 3])
        error('BE2_div_sym_kappa_periodic:InvalidV', 'v must be Ny-by-Nx-by-3.');
    end

    [vx, vy, lap] = BE2_periodic_derivatives(v, ops);
    [vxx, vxy] = BE2_periodic_derivatives(vx, ops);
    [~, vyy] = BE2_periodic_derivatives(vy, ops);

    div_sym = zeros(ops.Ny, ops.Nx, 3);
    div_sym(:, :, 1) = 2 * vxx(:, :, 1) + vyy(:, :, 1) + vxy(:, :, 2);
    div_sym(:, :, 2) = vxy(:, :, 1) + vxx(:, :, 2) + 2 * vyy(:, :, 2);
    div_sym(:, :, 3) = lap(:, :, 3);
end
