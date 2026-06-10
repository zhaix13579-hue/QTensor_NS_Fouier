function y = BE2_apply_P0_spectral_local_preconditioner(prec, r)
%BE2_APPLY_P0_SPECTRAL_LOCAL_PRECONDITIONER Apply approximate P0 inverse.
    validate_prec(prec, r);
    ops = struct('Nx', prec.Nx, 'Ny', prec.Ny);
    [rq, rv] = BE2_unpack_unknown_qv(r, ops);
    yq = zeros(prec.Ny, prec.Nx, 5);
    yv = zeros(prec.Ny, prec.Nx, 3);

    for comp = 1:5
        yq(:, :, comp) = real(ifft2(fft2(rq(:, :, comp)) ./ prec.q_denom));
    end

    vhat1 = fft2(rv(:, :, 1));
    vhat2 = fft2(rv(:, :, 2));
    vhat3 = fft2(rv(:, :, 3));
    k2_safe = prec.K2;
    k2_safe(prec.zero_mode_mask) = 1;
    dot_hat = (prec.KX .* vhat1 + prec.KY .* vhat2) ./ k2_safe;
    proj1 = vhat1 - prec.KX .* dot_hat;
    proj2 = vhat2 - prec.KY .* dot_hat;
    proj1(prec.zero_mode_mask) = vhat1(prec.zero_mode_mask);
    proj2(prec.zero_mode_mask) = vhat2(prec.zero_mode_mask);
    yv(:, :, 1) = real(ifft2(proj1 ./ prec.v_denom));
    yv(:, :, 2) = real(ifft2(proj2 ./ prec.v_denom));
    yv(:, :, 3) = real(ifft2(vhat3 ./ prec.v_denom));

    y = BE2_pack_unknown_qv(yq, yv);
end

function validate_prec(prec, r)
    required = {'Nx', 'Ny', 'KX', 'KY', 'K2', 'q_denom', ...
        'v_denom', 'zero_mode_mask'};
    for k = 1:numel(required)
        if ~isstruct(prec) || ~isfield(prec, required{k})
            error('BE2_apply_P0_spectral_local_preconditioner:InvalidPrec', ...
                'prec.%s is required.', required{k});
        end
    end
    if ~isvector(r) || numel(r) ~= 8 * prec.Nx * prec.Ny
        error('BE2_apply_P0_spectral_local_preconditioner:InvalidRhs', ...
            'r must have length 8*Nx*Ny.');
    end
end
