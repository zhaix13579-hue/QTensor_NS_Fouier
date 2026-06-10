function [fx, fy, lap] = BE2_periodic_derivatives(f, ops)
%BE2_PERIODIC_DERIVATIVES Fourier dx, dy, and Laplacian.
    validate_field(f, ops);
    F = reshape(f, ops.Ny, ops.Nx, []);
    fx_pages = zeros(size(F));
    fy_pages = zeros(size(F));
    lap_pages = zeros(size(F));

    for k = 1:size(F, 3)
        fhat = fft2(F(:, :, k));
        fx_pages(:, :, k) = real(ifft2(1i * ops.KX .* fhat));
        fy_pages(:, :, k) = real(ifft2(1i * ops.KY .* fhat));
        lap_pages(:, :, k) = real(ifft2(-ops.K2 .* fhat));
    end

    fx = reshape(fx_pages, size(f));
    fy = reshape(fy_pages, size(f));
    lap = reshape(lap_pages, size(f));
end

function validate_field(f, ops)
    if size(f, 1) ~= ops.Ny || size(f, 2) ~= ops.Nx
        error('BE2_periodic_derivatives:SizeMismatch', ...
            'field size must start with Ny-by-Nx.');
    end
end

