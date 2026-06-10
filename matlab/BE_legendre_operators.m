function ops = BE_legendre_operators(n, Length)
    % Build Legendre-Gauss-Lobatto collocation operators on
    % [-Length/2, Length/2]^2.
    %
    % Matrices are stored with MATLAB's meshgrid convention:
    %   F(row, col) = F(y_row, x_col).
    % Therefore d/dx is F * Dx.' and d/dy is Dy * F.

    if nargin < 2 || isempty(Length)
        Length = 2;
    end

    if n < 2
        error('n must be at least 2 for Legendre-Gauss-Lobatto nodes.');
    end

    [xi, w_ref] = lgl_nodes_weights(n);
    x = (Length / 2) * xi;
    w = (Length / 2) * w_ref;

    D_ref = barycentric_diff_matrix(xi);
    D = (2 / Length) * D_ref;

    [X, Y] = meshgrid(x, x);
    [W_X, W_Y] = meshgrid(w, w);

    boundary_mask = false(n, n);
    boundary_mask(1, :) = true;
    boundary_mask(end, :) = true;
    boundary_mask(:, 1) = true;
    boundary_mask(:, end) = true;

    ops = struct();
    ops.n = n;
    ops.Length = Length;
    ops.x = x;
    ops.y = x;
    ops.X = X;
    ops.Y = Y;
    ops.wx = w;
    ops.wy = w;
    ops.w2d = W_X .* W_Y;
    ops.Dx = D;
    ops.Dy = D;
    ops.Dxx = D * D;
    ops.Dyy = D * D;
    ops.boundary_mask = boundary_mask;
    ops.interior_mask = ~boundary_mask;
    ops.boundary_nodes = find(boundary_mask(:));
    ops.interior_nodes = find(~boundary_mask(:));
end

function [x, w] = lgl_nodes_weights(n)
    % Return ascending LGL nodes x in [-1,1] and quadrature weights w.
    N = n - 1;

    if N == 1
        x = [-1; 1];
        w = [1; 1];
        return;
    end

    half_turn = 4 * atan(1);
    x = cos(half_turn * (0:N)' / N);
    P = zeros(n, n);
    x_old = 2 * ones(size(x));

    while max(abs(x - x_old)) > eps
        x_old = x;
        P(:, 1) = 1;
        P(:, 2) = x;

        for k = 2:N
            P(:, k + 1) = ((2 * k - 1) * x .* P(:, k) - (k - 1) * P(:, k - 1)) / k;
        end

        x = x_old - (x .* P(:, n) - P(:, n - 1)) ./ (n * P(:, n));
    end

    w = 2 ./ (N * n * P(:, n) .^ 2);

    x = flipud(x);
    w = flipud(w);
end

function D = barycentric_diff_matrix(x)
    n = numel(x);
    lambda = ones(n, 1);

    for j = 1:n
        lambda(j) = 1 / prod(x(j) - x([1:j-1, j+1:n]));
    end

    D = zeros(n, n);

    for i = 1:n
        for j = 1:n
            if i ~= j
                D(i, j) = lambda(j) / lambda(i) / (x(i) - x(j));
            end
        end

        D(i, i) = -sum(D(i, [1:i-1, i+1:n]));
    end
end
