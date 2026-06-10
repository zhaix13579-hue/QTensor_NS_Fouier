function adv_v = BE2_advect_vfield_periodic(v_adv, v_target, ops)
%BE2_ADVECT_VFIELD_PERIODIC Compute v_adv · grad(v_target) on a periodic grid.
%   v_adv and v_target are Ny-by-Nx-by-3.  Only v_adv(:,:,1:2) advect,
%   while all three v_target components are transported.
    validate_vfield(v_adv, ops, 'v_adv');
    validate_vfield(v_target, ops, 'v_target');

    [vx, vy] = BE2_periodic_derivatives(v_target, ops);
    adv_v = zeros(ops.Ny, ops.Nx, 3);
    for comp = 1:3
        adv_v(:, :, comp) = v_adv(:, :, 1) .* vx(:, :, comp) ...
            + v_adv(:, :, 2) .* vy(:, :, comp);
    end
end

function validate_vfield(v, ops, name)
    if ndims(v) ~= 3 || ~isequal(size(v), [ops.Ny, ops.Nx, 3])
        error('BE2_advect_vfield_periodic:InvalidVField', ...
            '%s must be Ny-by-Nx-by-3.', name);
    end
end
