function lap = BE2_periodic_laplacian(f, ops)
%BE2_PERIODIC_LAPLACIAN Fourier periodic Laplacian.
    [~, ~, lap] = BE2_periodic_derivatives(f, ops);
end

