function adv_q = BE2_advect_qfield_periodic(v, q, ops)
%BE2_ADVECT_QFIELD_PERIODIC Compute v · grad(q) on the periodic grid.
%   v is Ny-by-Nx-by-3 and q is Ny-by-Nx-by-5.  Only v1 and v2 advect the
%   two-dimensional periodic q-field; v3 is ignored.
    validate_v_q(v, q, ops);

    [qx, qy] = BE2_periodic_derivatives(q, ops);
    adv_q = zeros(size(q));
    for comp = 1:5
        adv_q(:, :, comp) = v(:, :, 1) .* qx(:, :, comp) ...
            + v(:, :, 2) .* qy(:, :, comp);
    end
end

function validate_v_q(v, q, ops)
    if ndims(v) ~= 3 || ~isequal(size(v), [ops.Ny, ops.Nx, 3])
        error('BE2_advect_qfield_periodic:InvalidV', 'v must be Ny-by-Nx-by-3.');
    end
    if ndims(q) ~= 3 || ~isequal(size(q), [ops.Ny, ops.Nx, 5])
        error('BE2_advect_qfield_periodic:InvalidQ', 'q must be Ny-by-Nx-by-5.');
    end
end
