function diag = test_BE2_periodic_poisson_solve()
%TEST_BE2_PERIODIC_POISSON_SOLVE Verify Poisson sign convention.
    ops = BE2_periodic_operators(32, 32, 2*pi, 2*pi);
    phi_exact = sin(2*ops.X) .* cos(3*ops.Y);
    rhs = -13 * phi_exact;
    [phi, info] = BE2_periodic_poisson_solve(rhs, ops);
    phi_exact = phi_exact - mean(phi_exact(:));

    rel_error = norm(phi(:) - phi_exact(:), 2) / norm(phi_exact(:), 2);
    sign_error = norm(phi(:) + phi_exact(:), 2) / norm(phi_exact(:), 2);
    phi_mean = mean(phi(:));

    if rel_error > 1e-12
        error('test_BE2_periodic_poisson_solve:Failed', ...
            'Poisson relative error %.16e > 1e-12', rel_error);
    end
    if sign_error < 1
        error('test_BE2_periodic_poisson_solve:Failed', ...
            'Poisson sign check suspicious: sign_error %.16e', sign_error);
    end
    if abs(phi_mean) > 1e-14
        error('test_BE2_periodic_poisson_solve:Failed', ...
            'Poisson mean %.16e is not zero', phi_mean);
    end

    diag = struct();
    diag.relative_poisson_error = rel_error;
    diag.sign_error_for_negative_solution = sign_error;
    diag.mean_phi_numeric = phi_mean;
    diag.poisson_residual_rel = info.residual_rel;
end

