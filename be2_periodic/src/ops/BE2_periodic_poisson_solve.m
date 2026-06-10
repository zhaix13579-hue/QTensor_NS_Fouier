function [phi, info] = BE2_periodic_poisson_solve(rhs, ops)
%BE2_PERIODIC_POISSON_SOLVE Solve Delta phi = rhs with zero mean.
    if ~isequal(size(rhs), [ops.Ny, ops.Nx])
        error('BE2_periodic_poisson_solve:SizeMismatch', ...
            'rhs must be Ny-by-Nx.');
    end

    rhs_mean = mean(rhs(:));
    rhs0 = rhs - rhs_mean;
    rhs_hat = fft2(rhs0);
    K2 = ops.K2;
    K2(1, 1) = 1;

    phi_hat = -rhs_hat ./ K2;
    phi_hat(1, 1) = 0;
    phi = real(ifft2(phi_hat));
    phi = phi - mean(phi(:));

    if nargout > 1
        residual = BE2_periodic_laplacian(phi, ops) - rhs0;
        info = struct();
        info.rhs_mean = rhs_mean;
        info.solution_mean = mean(phi(:));
        info.residual_norm = norm(residual(:), 2);
        info.residual_rel = info.residual_norm / max(1, norm(rhs0(:), 2));
    end
end

