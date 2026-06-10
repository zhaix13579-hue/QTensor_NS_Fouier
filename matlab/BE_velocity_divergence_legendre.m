function [divv, stats] = BE_velocity_divergence_legendre(qv, ops)
    % Compute the discrete LGL divergence of the in-plane velocity.
    %
    % State layout:
    %   qv = (q1,q2,q3,q4,q5,v1,v2,v3) at every LGL node.
    % Matrix layout:
    %   F(row,col) = F(y_row,x_col), so
    %   div(v) = d_x v1 + d_y v2 = v1*Dx.' + Dy*v2.
    %
    % The pressure projection used by this Dirichlet code is an interior
    % incompressibility correction.  Therefore max_interior is the primary
    % diagnostic. max_all is still reported because LGL boundary derivatives
    % can be large after imposing no-slip Dirichlet values.

    n = ops.n;
    v1 = reshape(qv(6:8:end), n, n);
    v2 = reshape(qv(7:8:end), n, n);

    divv = v1 * ops.Dx.' + ops.Dy * v2;

    if nargout >= 2
        abs_div = abs(divv);
        stats = struct();
        stats.max_all = max(abs_div(:));

        if any(ops.interior_mask(:))
            stats.max_interior = max(abs_div(ops.interior_mask));
            stats.l2_interior = sqrt(sum(ops.w2d(ops.interior_mask) .* divv(ops.interior_mask).^2));
        else
            stats.max_interior = NaN;
            stats.l2_interior = NaN;
        end

        if any(ops.boundary_mask(:))
            stats.max_boundary = max(abs_div(ops.boundary_mask));
        else
            stats.max_boundary = NaN;
        end

        stats.l2_all = sqrt(sum(ops.w2d(:) .* divv(:).^2));
        stats.weighted_mean = sum(ops.w2d(:) .* divv(:)) / sum(ops.w2d(:));
    end
end
