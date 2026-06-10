function divv = BE2_periodic_divergence(v, ops)
%BE2_PERIODIC_DIVERGENCE Divergence of 2D-space, 3D-valued velocity.
    if ndims(v) ~= 3 || size(v, 3) < 2
        error('BE2_periodic_divergence:InvalidVelocity', ...
            'v must be Ny-by-Nx-by-at-least-2.');
    end
    if size(v, 1) ~= ops.Ny || size(v, 2) ~= ops.Nx
        error('BE2_periodic_divergence:SizeMismatch', ...
            'velocity grid size must match ops.');
    end

    [v1x, ~] = BE2_periodic_derivatives(v(:, :, 1), ops);
    [~, v2y] = BE2_periodic_derivatives(v(:, :, 2), ops);
    divv = v1x + v2y;
end

