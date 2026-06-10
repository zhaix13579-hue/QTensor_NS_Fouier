function [Fx, Fy, Fxx, Fxy, Fyy] = BE_legendre_derivatives(F, ops)
    % Legendre collocation derivatives for arrays with layout F(y,x,page).
    %
    % For meshgrid-style matrices, x varies along columns and y along rows.
    % The derivative matrix D satisfies fp(i) = sum_j D(i,j) f(j).
    %
    % The tensor-product differentiation rules are
    %
    %     partial_x F = F * Dx^T,
    %     partial_y F = Dy * F.
    %
    % Higher derivatives use Dxx = Dx*Dx and Dyy = Dy*Dy. The mixed
    % derivative is Dy * F * Dx^T. Outputs are computed only when requested,
    % which is important because many terms need only first derivatives.

    need_y = nargout >= 2;
    need_xx = nargout >= 3;
    need_xy = nargout >= 4;
    need_yy = nargout >= 5;

    Fx = zeros(size(F));

    if need_y
        Fy = zeros(size(F));
    end

    if need_xx
        Fxx = zeros(size(F));
    end

    if need_xy
        Fxy = zeros(size(F));
    end

    if need_yy
        Fyy = zeros(size(F));
    end

    for k = 1:size(F, 3)
        Fk = F(:, :, k);
        Fx(:, :, k) = Fk * ops.Dx.';

        if need_y
            Fy(:, :, k) = ops.Dy * Fk;
        end

        if need_xx
            Fxx(:, :, k) = Fk * ops.Dxx.';
        end

        if need_xy
            Fxy(:, :, k) = ops.Dy * Fk * ops.Dx.';
        end

        if need_yy
            Fyy(:, :, k) = ops.Dyy * Fk;
        end
    end
end
