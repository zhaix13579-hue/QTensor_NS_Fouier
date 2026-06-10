function diag = test_BE2_periodic_derivatives()
%TEST_BE2_PERIODIC_DERIVATIVES Verify Fourier derivative signs.
    ops = BE2_periodic_operators(32, 32, 2*pi, 2*pi);
    X = ops.X;
    Y = ops.Y;
    f = sin(2*X) .* cos(3*Y);

    fx_exact = 2*cos(2*X) .* cos(3*Y);
    fy_exact = -3*sin(2*X) .* sin(3*Y);
    lap_exact = -13*f;

    [fx, fy, lap] = BE2_periodic_derivatives(f, ops);
    dx_rel = relerr(fx, fx_exact);
    dy_rel = relerr(fy, fy_exact);
    lap_rel = relerr(lap, lap_exact);

    assert_below(dx_rel, 1e-12, 'dx derivative');
    assert_below(dy_rel, 1e-12, 'dy derivative');
    assert_below(lap_rel, 1e-12, 'laplacian');

    fpages = cat(3, f, 2*f);
    [fxp, fyp, lapp] = BE2_periodic_derivatives(fpages, ops);
    page_rel = max([relerr(fxp(:, :, 2), 2*fx_exact), ...
                    relerr(fyp(:, :, 2), 2*fy_exact), ...
                    relerr(lapp(:, :, 2), 2*lap_exact)]);
    assert_below(page_rel, 1e-12, 'paged derivative');

    diag = struct();
    diag.dx_relative_error = dx_rel;
    diag.dy_relative_error = dy_rel;
    diag.laplacian_relative_error = lap_rel;
    diag.paged_relative_error = page_rel;
end

function e = relerr(a, b)
    e = norm(a(:) - b(:), 2) / max(1, norm(b(:), 2));
end

function assert_below(value, tol, name)
    if value > tol
        error('test_BE2_periodic_derivatives:Failed', '%s error %.16e > %.16e', name, value, tol);
    end
end

