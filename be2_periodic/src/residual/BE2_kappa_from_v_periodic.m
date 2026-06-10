function kappa = BE2_kappa_from_v_periodic(v, ops)
%BE2_KAPPA_FROM_V_PERIODIC Velocity-gradient tensor on a 2D periodic grid.
%   v is Ny-by-Nx-by-3.  The output is Ny-by-Nx-by-3-by-3 with
%
%       kappa_{i1} = dx(v_i),  kappa_{i2} = dy(v_i),  kappa_{i3} = 0.
%
%   This matches the old Legendre convention used by
%   computeKappaTNProjection_legendre: derivative direction 1 is x and
%   direction 2 is y for each velocity component i=1,2,3.
    if ndims(v) ~= 3 || ~isequal(size(v), [ops.Ny, ops.Nx, 3])
        error('BE2_kappa_from_v_periodic:InvalidV', 'v must be Ny-by-Nx-by-3.');
    end

    [vx, vy] = BE2_periodic_derivatives(v, ops);
    kappa = zeros(ops.Ny, ops.Nx, 3, 3);
    for comp = 1:3
        kappa(:, :, comp, 1) = vx(:, :, comp);
        kappa(:, :, comp, 2) = vy(:, :, comp);
    end
end
