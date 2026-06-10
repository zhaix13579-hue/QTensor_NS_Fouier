function gradp = BE2_pressure_gradient_periodic(p, ops)
%BE2_PRESSURE_GRADIENT_PERIODIC Compute grad(p) as a Ny-by-Nx-by-3 field.
%   The third component is exactly zero because the periodic prototype uses
%   two spatial dimensions.
    if ~ismatrix(p) || ~isequal(size(p), [ops.Ny, ops.Nx])
        error('BE2_pressure_gradient_periodic:InvalidPressure', ...
            'p must be Ny-by-Nx.');
    end

    [px, py] = BE2_periodic_derivatives(p, ops);
    gradp = zeros(ops.Ny, ops.Nx, 3);
    gradp(:, :, 1) = px;
    gradp(:, :, 2) = py;
end
