function bc = BE_default_dirichlet_bc(kind)
    % Default nonhomogeneous Dirichlet data for the Legendre driver.
    %
    % Replace bc.q and bc.v with user-supplied function handles for another
    % Dirichlet problem. Each handle must accept (X,Y,t) and return n-by-n-by-k
    % arrays with k=5 for Q and k=3 for velocity.
    %
    % The default is a smooth two-dimensional Beris-Edwards Dirichlet
    % condition:
    %
    %     Q_b = s_b (n_b n_b^T - I/3),   v_b = 0.
    %
    % Here n_b is a smooth in-plane director prescribed on the square boundary.
    % This is a non-periodic boundary condition; the Legendre code enforces it
    % by replacing boundary residual rows with q_i - g_i = 0. Strong normal
    % and tangent anchoring are still available as explicit options.

    % Recommended choices:
    %   'smooth_demo'       : smooth manufactured boundary, best for debugging.
    %   'uniform'           : constant uniaxial anchoring.
    %   'strong_tangent'    : planar anchoring along the square boundary.
    %   'strong_normal'     : homeotropic anchoring on the square boundary.
    %   'plus_half_defect'  : topological +1/2 boundary data for defect tests.

    if nargin < 1 || isempty(kind)
        kind = 'smooth_demo';
    end

    kind = lower(strrep(char(kind), '-', '_'));

    switch kind
        case {'uniform', 'constant'}
            bc.q = @uniform_q_bc;
            bc.v = @zero_v_bc;
            bc.description = 'constant uniaxial Dirichlet Q, no-slip velocity';
        case {'plus_half_defect', 'half_defect', 'defect'}
            bc.q = @plus_half_defect_q_bc;
            bc.v = @zero_v_bc;
            bc.description = '+1/2 topological Dirichlet Q, no-slip velocity';
        case {'minus_half_defect'}
            bc.q = @minus_half_defect_q_bc;
            bc.v = @zero_v_bc;
            bc.description = '-1/2 topological Dirichlet Q, no-slip velocity';
        case {'strong_normal', 'normal', 'homeotropic'}
            bc.q = @strong_normal_q_bc;
            bc.v = @zero_v_bc;
            bc.description = '2D strong-normal Dirichlet Q, no-slip velocity';
        case {'strong_tangent', 'tangent', 'planar'}
            bc.q = @strong_tangent_q_bc;
            bc.v = @zero_v_bc;
            bc.description = '2D strong-tangent Dirichlet Q, no-slip velocity';
        case {'smooth_demo', 'smooth', 'stationary', 'dissipative'}
            bc.q = @smooth_demo_q_bc;
            bc.v = @zero_v_bc;
            bc.description = 'smooth stationary demonstration Q, zero velocity';
        case {'time_dependent_demo', 'moving'}
            bc.q = @time_dependent_q_bc;
            bc.v = @time_dependent_v_bc;
            bc.description = 'time-dependent demonstration data';
        otherwise
            error('Unknown Dirichlet boundary kind: %s.', kind);
    end
end


function Q = uniform_q_bc(X, Y, t)
    %#ok<INUSD>
    s = 0.45 * ones(size(X));
    theta = (pi / 6) * ones(size(X));
    Q = q_from_s_theta(s, theta, X);
end

function Q = plus_half_defect_q_bc(X, Y, t)
    %#ok<INUSD>
    % For a nematic Q tensor, n and -n are equivalent.  The director angle
    % theta = arg(x+iy)/2 therefore gives continuous Q data with topological
    % charge +1/2 on the square boundary, and typically drives an interior
    % defect when the initial condition is incompatible with it.
    theta = 0.5 * atan2(Y, X);
    s = 0.45 * ones(size(X));
    Q = q_from_s_theta(s, theta, X);
end

function Q = minus_half_defect_q_bc(X, Y, t)
    %#ok<INUSD>
    theta = -0.5 * atan2(Y, X);
    s = 0.45 * ones(size(X));
    Q = q_from_s_theta(s, theta, X);
end

function Q = strong_normal_q_bc(X, Y, t)
    %#ok<INUSD>
    [n1, n2] = square_boundary_director(X, Y, 'normal');
    s = 0.45 * ones(size(X));
    Q = q_from_s_director(s, n1, n2, zeros(size(X)));
end

function Q = strong_tangent_q_bc(X, Y, t)
    %#ok<INUSD>
    [n1, n2] = square_boundary_director(X, Y, 'tangent');
    s = 0.45 * ones(size(X));
    Q = q_from_s_director(s, n1, n2, zeros(size(X)));
end

function Q = smooth_demo_q_bc(X, Y, t)
    %#ok<INUSD>
    theta = 0.5235987755982988 + 0.08 * cos(X) + 0.05 * sin(Y);
    s = 0.45 + 0.03 * cos(X + Y);
    Q = q_from_s_theta(s, theta, X);
end

function V = zero_v_bc(X, Y, t)
    %#ok<INUSD>
    V = zeros([size(X), 3]);
end

function Q = time_dependent_q_bc(X, Y, t)
    % Demonstration data only. Because theta depends on t, this boundary can
    % exchange energy with the interior and should not be used to verify
    % monotone total-energy decay.
    theta = 0.5235987755982988 + 0.08 * cos(X) + 0.05 * sin(Y) + 0.02 * sin(t);
    s = 0.45 + 0.03 * cos(X + Y);
    Q = q_from_s_theta(s, theta, X);
end

function V = time_dependent_v_bc(X, Y, t)
    amp = 0.02 * cos(0.25 * t);
    V = zeros([size(X), 3]);
    V(:, :, 1) = amp * sin(Y);
    V(:, :, 2) = -amp * sin(X);
    V(:, :, 3) = 0.01 * sin(X + Y);
end

function [n1, n2] = square_boundary_director(X, Y, anchoring)
    % Director for a square boundary in the x-y plane. The sign of n is not
    % important for Q, so left/right share x alignment and top/bottom share y.
    absX = abs(X);
    absY = abs(Y);
    use_x_side = absX >= absY;

    switch anchoring
        case 'normal'
            n1 = double(use_x_side);
            n2 = double(~use_x_side);
        case 'tangent'
            n1 = double(~use_x_side);
            n2 = double(use_x_side);
        otherwise
            error('Unknown anchoring type: %s.', anchoring);
    end

    corner_tol = 32 * eps(max(1, max(abs([X(:); Y(:)]))));
    is_corner = abs(absX - absY) <= corner_tol & absX > 0 & absY > 0;

    if any(is_corner(:))
        inv_sqrt2 = 1 / sqrt(2);

        switch anchoring
            case 'normal'
                n1(is_corner) = inv_sqrt2;
                n2(is_corner) = inv_sqrt2;
            case 'tangent'
                n1(is_corner) = inv_sqrt2;
                n2(is_corner) = -inv_sqrt2;
        end
    end
end

function Q = q_from_s_theta(s, theta, X)
    n1 = cos(theta);
    n2 = sin(theta);
    n3 = zeros(size(X));
    Q = q_from_s_director(s, n1, n2, n3);
end

function Q = q_from_s_director(s, n1, n2, n3)
    Q11 = s .* (n1 .^ 2 - 1 / 3);
    Q12 = s .* (n1 .* n2);
    Q13 = s .* (n1 .* n3);
    Q22 = s .* (n2 .^ 2 - 1 / 3);
    Q23 = s .* (n2 .* n3);

    Q = zeros([size(s), 5]);
    Q(:, :, 1) = 3 / 2 * Q11;
    Q(:, :, 2) = Q22 + 1 / 3 * Q(:, :, 1);
    Q(:, :, 3) = 2 * Q12;
    Q(:, :, 4) = 2 * Q13;
    Q(:, :, 5) = 2 * Q23;
end
